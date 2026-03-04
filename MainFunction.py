from Bio.Seq import Seq
from pandas import DataFrame
from Mutation import Mutation_Codon,Mutation_Position
import numpy as np
import pandas as pd
import Constant
import itertools
import os
import zipfile
from io import BytesIO


def _load_codon_freq_table() -> DataFrame:
    resource_name = "CodonFreq.xlsx"
    candidate_paths = [
        os.path.join(Constant.getScriptPath(), resource_name),
        os.path.join(os.path.dirname(os.path.abspath(__file__)), resource_name),
    ]

    for file_path in candidate_paths:
        if os.path.isfile(file_path):
            return pd.read_excel(file_path, sheet_name="Sheet1", index_col=None)

    loader = globals().get("__loader__", None)
    archive_path = getattr(loader, "archive", None)
    if archive_path and os.path.isfile(archive_path):
        with zipfile.ZipFile(archive_path) as archive:
            with archive.open(resource_name) as excel_file:
                return pd.read_excel(BytesIO(excel_file.read()), sheet_name="Sheet1", index_col=None)

    raise FileNotFoundError(f"can not find {resource_name}")

def getPosMutationList(mutation_df:DataFrame):
    Mutation_pos_list:list[Mutation_Position] = list()
    for col_value in mutation_df.columns:
        try:
            position = int(col_value)
        except:
            position = int(col_value[1:])
            
        mutation_list:list[Mutation_Codon] = list()
        for index_value in mutation_df.index:
            value = np.float64(mutation_df.at[index_value,col_value])
            if not np.isnan(value):
                mutation_codon = Mutation_Codon()
                if len(index_value) >= 3:
                    # 字符串长度大于3的被认为是密码子
                    mutation_codon.codon = str(index_value[:3]).upper()
                    mutation_codon.amino = str(Seq(mutation_codon.codon).translate()).upper()
                elif len(index_value) == 1:
                    # 字符串长度为1的被认为是氨基酸
                    mutation_codon.amino = str(index_value).upper()
                mutation_codon.freq = value
                mutation_list.append(mutation_codon)
                
        if len(mutation_list) > 0:
            Mutation_pos_list.append(Mutation_Position(position=position,codons=mutation_list))
    return Mutation_pos_list

def getCodonFreq(species="Homo Sapiens"):
    # species = ["Homo sapiens","Mus musculus","Oryctolagus cuniculus","Oryza sativa","Triticum aestivum","Arabidopsis thaliana","Zea mays"]

    if species is None:
        species = "Homo Sapiens"
        
    raw_df = _load_codon_freq_table()
    columns = raw_df.columns.tolist()
    if species not in columns:
        return None
    columns[:2] = ["Amino","Codon"]
    raw_df.columns = columns
    Codon_Dict:dict[str,list[Mutation_Codon]] = dict()
    for j,row in raw_df.iterrows():
        amino:str = str(row['Amino']).upper()
        codon:str = str(row['Codon']).upper()
        codon = codon.replace('U','T')
        frequency = float(row[species])
        m_codon = Mutation_Codon(codon,amino,'+',frequency)
        if amino not in Codon_Dict:
            Codon_Dict[amino] = list()
        Codon_Dict[amino].append(m_codon)

    for k in Codon_Dict.keys():
        Codon_Dict[k].sort(key=lambda x: x.freq,reverse=True)
    
    return Codon_Dict

#############################判断组合是否符合要求
# mutation_dict key为rawseq突变位置的索引值
def combin_check(raw_seq:str, resolution_dict:dict[int,list[Mutation_Codon]],enzyme_dict:dict[str,str]):
    
    seq_list = list(raw_seq)
    unvalid_seq_list:list[str] = list()
    m_pos_list = sorted(list(resolution_dict.keys()))
    all_lists = [[v.codon for v in resolution_dict[k]] for k in m_pos_list if v.codon is not None]
    # 获取所有组合
    for combin_list in itertools.product(*all_lists):
        for i in range(len(m_pos_list)):
            m_pos = m_pos_list[i]
            codon = combin_list[i]
            seq_list[m_pos:m_pos+len(codon)] = list(codon)
        new_seq = "".join(seq_list)
        new_seq_rc = str(Seq(new_seq).reverse_complement())
        for e in enzyme_dict.values():
            if e in new_seq or e in new_seq_rc:
                return False
    return True
        
# 将序列拆分成小段，减少识别酶切位点所需的组合数
# 输入为密码子位置
# 输出结果列表索引值，且为前闭后开区间
def getCheckRegions(m_pos_list:list[int], max_enzyme_len):
    check_region_list:list[tuple[int,int]] = list() #保存分段信息
    j=0
    while(j < len(m_pos_list)):
        for k in range(j+1,len(m_pos_list)):
            if (m_pos_list[k] - m_pos_list[k-1]-1)*3 >= max_enzyme_len:
                break
        check_region_list.append([j,k])
        j = k
    return check_region_list


# 避免酶切位点（开发中）
def codonVoidEnzyme(raw_seq:str, mutation_df:DataFrame, enzyme_dict:dict[str,str], species_name):
    Codon_Freq = getCodonFreq(species_name)
    Mutation_pos_list:list[Mutation_Position] = getPosMutationList(mutation_df)
     # 突变位置列表（密码子位置）
    m_pos_list:list[int] = [m.pos for m in Mutation_pos_list]
    m_pos_list.sort()
    
    max_enzyme_len = max([len(v) for v in enzyme_dict.values()])
    check_region_list:list[tuple[int,int]] = getCheckRegions(m_pos_list,max_enzyme_len)
    
    for j1,j2 in check_region_list:
        start_index = max(0,(m_pos_list[j1]-1)*3 - max_enzyme_len+1)
        end_index = m_pos_list[j2-1]*3+max_enzyme_len-1
        m_seq = raw_seq[start_index:end_index]  #获取目标序列
        
        resolution_dict:dict[int,list[Mutation_Codon]] = dict()    #结果列表
        for col_j in range(j1,j2):
            m_pos = m_pos_list[col_j]
            m_pos = (m_pos-1)*3 - start_index
            resolution_dict[m_pos] = list()
            for row_i in range(mutation_df.shape[0]):
                amino = mutation_df.index[row_i]
                if not np.isnan(mutation_df.iat[row_i,col_j]):
                    m_codon = Mutation_Codon(None,amino,'+',0)
                    m_codon.codon = Codon_Freq[m_codon.amino][int(m_codon.freq)]
                    resolution_dict[m_pos].append(m_codon)
                    
        iter_num = 200
        for _ in range(iter_num):      
            is_valid = combin_check(m_seq, resolution_dict, enzyme_dict)
            
        
        
    
    return Mutation_pos_list
        