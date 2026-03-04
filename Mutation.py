from Bio.Seq import Seq

class Mutation_Codon:
    
    def __init__(self, codon:str|None=None, amino:str|None=None, strand='+', freq=1.0):
        self.codon = codon
        self.amino = amino
        self.strand:str = strand
        self.freq:float = freq


class Mutation_Position:
    
    def __init__(self, position:int, codons:list[Mutation_Codon]=list(), strand:str='+',):
        # 密码子位置(1开始)
        self.pos:int = position
        self.codons = codons
        self.strand:str = strand
        

class Mutation_Seq:
    def __init__(self, seq, start=0, strand = '+'):
        self.seq = seq
        # 序列起始位置(与位置为1的密码子的相对位置，默认0)
        self.start = start
        # 正负链方向(默认正链)
        self.strand = strand
        self.freq=1
    
    def seq_extend(self, mutation_position:Mutation_Position):
        if mutation_position.strand != self.strand:
            return None
        
        position_start_index = (mutation_position.pos-1)*3 - self.start
        if position_start_index < 0 or position_start_index >= len(self.seq):
            return None
        
        old_seq = self.seq
        old_rate = self.freq
        new_list:list[str] = list()
        new_rate_list:list[float] = list()
        
        
        mutation_codons = mutation_position.codons
        for mutation_codon in mutation_codons:
            replace_codon = mutation_codon.codon
            if replace_codon is None:
                continue
            if mutation_codon.strand != self.strand:
                replace_codon = str(Seq(replace_codon).reverse_complement())
                
            new_seq = old_seq[:position_start_index] + replace_codon + old_seq[position_start_index+len(replace_codon):]
            new_list.append(new_seq)
            new_rate_list.append(old_rate*mutation_codon.freq)
             
        return new_list,new_rate_list
    
    
    