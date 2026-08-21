import pandas as pd
import re
import openpyxl


#Dicionário para conversão do padrão de aminoácido do IUPAC para o padrão de 3 letas.
def converter_iupac_hgvs_protein_test(table):
    if 'HGVS_Protein' not in table.columns:
        raise ValueError("Coluna 'HGVS_Protein' não encontrada no DataFrame")

    iupac_hgvs = {
        'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys', 
        'E': 'Glu', 'Q': 'Gln', 'G': 'Gly', 'H': 'His', 'I': 'Ile', 
        'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro', 
        'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
        '*': '*', 'X': 'Ter'
    }

    # Regex para posições e aminoácidos primários (ex: P77_P78 -> Pro77_Pro78)
    pattern_main = re.compile(r'(p\.|_|\d)([A-Z\*])(?=\d|fs|del|ins|ext|=|Ter|$)')

    # Regex para capturar ins ou delins seguidos de letras maiúsculas (ex: insHP ou delinsHP)
    # 'delins' antes de 'ins' para evitar que o 'ins' seja capturado dentro de 'delins'
    pattern_ins = re.compile(r'(delins|ins)([A-Z]+)')

    def _convert_seq(match):
        op = match.group(1)      # 'ins' ou 'delins'
        seq = match.group(2)     # 'HP'
        # Converte cada letra da sequência inserida (H -> His, P -> Pro)
        converted_seq = "".join(iupac_hgvs.get(aa, aa) for aa in seq)
        return f"{op}{converted_seq}"

    def _convert(value):
        if not isinstance(value, str) or not value.startswith('p.'):
            return value

        # Mutação sinônima
        if value.endswith('='):
            val_base = value[:-1]
            converted = re.sub(r'([A-Z\*])', lambda m: iupac_hgvs.get(m.group(0), m.group(0)), val_base)
            return f"{converted}="

        # Converte a parte principal
        def _sub_main(match):
            prefix = match.group(1)
            aa = match.group(2)
            return f"{prefix}{iupac_hgvs.get(aa, aa)}"

        converted = pattern_main.sub(_sub_main, value)

        # Converte as sequências de inserção/deleção-inserção
        converted = pattern_ins.sub(_convert_seq, converted)

        return converted

    # Aplicação no DataFrame
    corrigido = table['HGVS_Protein'].apply(_convert)

    idx = table.columns.get_loc('HGVS_Protein') + 1
    if 'HGVS_Protein_Corig' in table.columns:
        table = table.drop(columns=['HGVS_Protein_Corig'])
        
    table.insert(loc=idx, column='HGVS_Protein_Corig', value=corrigido)

    return table




def converter_iupac_hgvs_cDNA(table):
    if 'HGVS_cDNA' not in table.columns:
        raise ValueError("Coluna 'HGVS_cDNA' não encontrada no DataFrame")

    # Regex para capturar:
    # Nucleotídeo de ref: ([A-Za-z])
    # Posição: (\d+(?:[+-]\d+)?) -> suporta ex: 123 ou 123+5 ou 45-2
    # Nucleotídeo alterado: ([A-Za-z])
    pattern = re.compile(r'^c\.(?P<ref>[A-Za-z])(?P<pos>\d+(?:[+-]\d+)?)(?P<alt>[A-Za-z])$')

    def _convert(value):
        if not isinstance(value, str) or not value.startswith('c.'):
            return value # Retornar o valor original evita perder dados se não começar com 'c.'

        match = pattern.match(value)
        if match:
            ref = match.group('ref')
            pos = match.group('pos')
            alt = match.group('alt')
            
            # Formata para o padrão HGVS c.posiçãoRef>Alt
            return f"c.{pos}{ref}>{alt}"
            
        return value

    # Aplica a conversão na coluna do DataFrame
    table['HGVS_cDNA_Corrig'] = table['HGVS_cDNA'].apply(_convert)

    cols = list(table.columns)
    if 'HGVS_cDNA' in cols and 'HGVS_cDNA_Corrig' in cols:
        idx = cols.index('HGVS_cDNA') + 1
        cols.insert(idx, cols.pop(cols.index('HGVS_cDNA_Corrig')))
        table = table[cols]
    return table