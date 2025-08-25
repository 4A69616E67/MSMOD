import os,sys

def getScriptPath():
    return sys.path[0]

ENZYME_DICT:dict[str,str] = {
    'NotI':'GCGGCCGC',
    'NheI':'GCTAGC',
    'BsaI':'GGTCTC',
    'NruI':'TCGCGA',
    'BamhI':'GGATCC',
    'EcorI':'GAATTC',
    'SalI':'GTCGAC',
    'NarI':'GGCGCC',
    'ApaI':'GGGCCC',
    'BpiL':'GAAGAC',
    'NdeI':'CATATG',
    'SpeI':'ACTAGT'
}

AMINO2CODON:dict[str,str] = {
"A":"GCT",
"C":"TGC",
"D":"GAC",
"E":"GAA",
"F":"TTC",
"G":"GGT",
"H":"CAT",
"I":"ATC",
"K":"AAA",
"L":"CTG",
"M":"ATG",
"N":"AAC",
"P":"CCG",
"Q":"CAG",
"R":"CGT",
"S":"TCT",
"T":"ACT",
"V":"GTT",
"W":"TGG",
"Y":"TAC",
}