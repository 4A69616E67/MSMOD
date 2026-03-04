from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
from pandas import DataFrame
import numpy as np
from Mutation import Mutation_Codon,Mutation_Position,Mutation_Seq
import sys,os
import Constant
from Option import MainOptionsInit
import MainFunction as MF



seq:SeqRecord
seq_dict:dict[str,SeqRecord] = dict()

if __name__ == '__main__':
    parser = MainOptionsInit()
    args = parser.parse_args()
    
    fasta_file = args.reference
    mutation_file = args.mutation
    split_file = args.split
    out_dir = args.outdir
    out_prefix = args.prefix

    species_name = args.species
    
    ###测试
    # fasta_file = "./ref/Tr12-L.ref.fa"
    # mutation_file = "./ref/突变表-Tr12-L.xlsx"
    # split_file = "./Lib-CVS-NNN.seq_split/Lib-CVS-NNN.oligos.xlsx"
    # species_name = "Homo sapiens"
    ###

    # seq_id = "NNN_Seq-2(-)"
    seq_record:SeqRecord
    for _ in SeqIO.parse(fasta_file,format="fasta"):
        seq_record = _
        break

    mutation_df:DataFrame = pd.read_excel(mutation_file, header=0, index_col=0)
    Mutation_pos_list:list[Mutation_Position] = MF.getPosMutationList(mutation_df)
    Codon_Freq = MF.getCodonFreq(species_name)

    # 突变位置列表（密码子位置）
    m_pos_list:list[int] = [m.pos for m in Mutation_pos_list]
    m_pos_list.sort()
    
       
    # 若没有直接指定密码子，则使用频率最高的密码子   
    for mpos in Mutation_pos_list:
        for c in mpos.codons:
            if c.codon is None:
                c.codon = Codon_Freq[c.amino][0].codon


    # ###############################################生成带NNN的序列##############################
    NNN_seq = str(seq_record.seq)
    for mpos in Mutation_pos_list:
        NNN_seq = NNN_seq[:(mpos.pos-1)*3] + 'NNN' + NNN_seq[mpos.pos*3:]

    print('>'+seq_record.id+"_NNN",file=sys.stderr)
    print(NNN_seq,file=sys.stderr)
    # ###########################################################################################
    
    # ########################################split文件处理#######################################
    # ---------------------------------------没有split文件就跳过----------------------------------
    if split_file is None or not os.path.isfile(split_file):
        sys.exit(0)
    
    # ---------------------------------有split文件则处理并输出新结果------------------------------
    split_df = pd.read_excel(split_file, header=None, index_col=None)
    split_df.columns = ["name","seq","length","region","strand"]
    for i,row in split_df.iterrows():
        # row = split_df.iloc[i,:]
        oligo_id = str(row['name'])
        oligo_seq = str(row["seq"])
        oligo_length = int(row["length"])
        oligo_region = [int(num) for num in str(row["region"])[1:-1].split(",")]
        oligo_strand = str(row["strand"])
        
        sub_mpos_list = list()
        for mpos in Mutation_pos_list:
            pos_index = (mpos.pos-1)*3
            if pos_index < oligo_region[0] or pos_index >= oligo_region[1]:
                continue
            sub_mpos_list.append(mpos)
        
        if len(sub_mpos_list) > 0:
            if oligo_strand == '+':
                mseq = Mutation_Seq(oligo_seq,start=oligo_region[0])
            else:
                mseq = Mutation_Seq(str(Seq(oligo_seq).reverse_complement()),start=oligo_region[0])
            
            old_mseq_list:list[Mutation_Seq] = list()
            new_mseq_list:list[Mutation_Seq] = list()
            old_mseq_list.append(mseq)
            for mpos in sub_mpos_list:
                for mseq in old_mseq_list:
                    new_str_list,new_rate_list = mseq.seq_extend(mpos)
                    for new_str,new_rate in zip(new_str_list,new_rate_list):
                        new_mseq = Mutation_Seq(seq=new_str,start=oligo_region[0])
                        new_mseq.freq = new_rate
                        new_mseq_list.append(new_mseq)
                old_mseq_list=new_mseq_list
                new_mseq_list=list()
            
            k=1
            for mseq in old_mseq_list:
                mseq_seq = mseq.seq
                if oligo_strand != '+':
                    mseq_seq = str(Seq(mseq_seq).reverse_complement())
                print(f"{oligo_id}-{k}\t{mseq_seq}\t{oligo_length}\t{oligo_region}\t{oligo_strand}\t{mseq.freq}")
                k+=1
        else:
            print(f"{oligo_id}\t{oligo_seq}\t{oligo_length}\t{oligo_region}\t{oligo_strand}\t{1}")
        