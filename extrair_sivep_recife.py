"""
Extrai os casos de SRAG do Recife do repositório do Ministério da Saúde.
1. git clone https://gitlab.com/cgcovid/dados-publicos.git
2. python extrair_sivep_recife.py "dados-publicos/Dados unificados/Unificado Srag"
Saída: srag_recife_sivep.csv (ano, tipo, semana, faixa etária, casos, óbitos)
Atenção: a aba "Completo" repete cada linha com UF = "BR"; só as linhas de PE são usadas.
"""
import os, sys
import pandas as pd

PASTA = sys.argv[1] if len(sys.argv) > 1 else "Dados unificados/Unificado Srag"
RECIFE = 261160
TIPOS = ["influenza_A_total", "influenza_B_total", "influenza_geral", "influenza_h1n1",
         "influenza_h3n2", "srag_total", "covid", "vsr"]
partes = []
for pasta_ano in sorted(os.listdir(PASTA)):
    if not os.path.isdir(os.path.join(PASTA, pasta_ano)):
        continue
    for tipo in TIPOS:
        d = pd.read_excel(os.path.join(PASTA, pasta_ano, f"{tipo}.xlsx"), sheet_name="Completo")
        d.columns = ["sem", "uf", "mun", "faixa", "cod", "reg", "casos", "obitos"]
        d = d[(pd.to_numeric(d.cod, errors="coerce") == RECIFE) & (d.uf == "PE")]
        partes.append(d.assign(ano=int(pasta_ano[:4]), arq=tipo))
df = pd.concat(partes)[["ano", "arq", "sem", "faixa", "casos", "obitos"]]
df.to_csv("srag_recife_sivep.csv", index=False)
print(df.groupby(["ano", "arq"]).casos.sum().unstack())
