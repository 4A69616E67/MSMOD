import argparse

def OptionsInit():
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument("-r", "--reference", required=True, help="wildtype reference fasta file")
    parser.add_argument("-m", "--mutation", required=True, help="mutation file [xlsx format]")
    parser.add_argument("-s","--species", default="Homo sapiens", help=f"species name [default 'Homo sapiens']")
    parser.add_argument("-o", "--outdir", default="./", help="output dir")
    parser.add_argument("-p", "--prefix", default="Test", help="output prefix")
    
    return parser

def MainOptionsInit():
    parser = OptionsInit()
    parser.add_argument("--split", default=None, help="split file [xlsx format]")
    return parser

def CodonOptOptionsInit():
    parser = OptionsInit()
    parser.add_argument("--enzyme", default=None, help="enzyme site [separate by commas]")
    parser.add_argument("-t", "--threads", type=int, default=1, help="threads need used [default 1]")
    return parser
    