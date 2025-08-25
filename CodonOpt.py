from Option import CodonOptOptionsInit
import MainFunction as MF
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import Constant
import sys,os
from pandas import DataFrame
import pandas as pd

if __name__ == '__main__':
    parser = CodonOptOptionsInit()
    args = parser.parse_args()
    
    fasta_file = args.reference
    mutation_file = args.mutation
    out_dir = args.outdir
    out_prefix = args.prefix
    threads = args.threads
    enzymes:str = args.enzyme
    species_name = args.species
    
    seq_record:SeqRecord
    for _ in SeqIO.parse(fasta_file,format="fasta"):
        seq_record = _
        break
    
    mutation_df:DataFrame = pd.read_excel(mutation_file, header=0, index_col=0)
    enzyme_dict:dict[str,str] = dict()
    for e in enzymes.split(','):
        if e in Constant.ENZYME_DICT:
            enzyme_dict[e] = Constant.ENZYME_DICT[e]
        else:
            print(f"can not find enzyme: {e}",file=sys.stderr)
            sys.exit(1)
    
    MF.codonVoidEnzyme(str(seq_record.seq),mutation_df,enzyme_dict,species_name)