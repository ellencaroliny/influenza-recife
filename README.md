# Modelagem SIR da Influenza A no Recife

Modelo SIR da Influenza A na cidade do Recife (PE), com vacinação por faixa etária e casos graves (SRAG). Os casos de SRAG por influenza A em moradores do Recife, registrados no SIVEP-Gripe de 2019 a 2026, servem para calibrar o modelo e comparar os resultados.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `Modelo_SIR_Influenza_Recife.pdf` | Artigo final |
| `artigo.tex` | Código LaTeX do artigo (usa a pasta `figuras/`) |
| `modelo_influenza_recife.py` | Modelo SIR, calibração, cenários de vacinação e gráficos |
| `extrair_sivep_recife.py` | Extrai os dados do Recife do repositório do Ministério da Saúde |
| `srag_recife_sivep.csv` | Dados já extraídos: ano, tipo de vírus, semana, faixa etária, casos e óbitos |
| `figuras/` | Gráficos gerados pelo modelo |
| `requirements.txt` | Bibliotecas Python necessárias |

## Como rodar

```bash
pip install -r requirements.txt
python modelo_influenza_recife.py
```

Os gráficos são salvos em `figuras/`, e os números aparecem no terminal. A execução leva alguns minutos por causa do intervalo de confiança da calibração.

Para extrair os dados de novo, a partir da fonte original:

```bash
git clone https://gitlab.com/cgcovid/dados-publicos.git
python extrair_sivep_recife.py "dados-publicos/Dados unificados/Unificado Srag"
```

## O que o modelo faz

1. **SIR clássico:** cenário base (R0 = 1,6) e seis variações de β e γ.
2. **Calibração com dados reais:** ajusta o SIR aos surtos de 2021–22 (H3N2) e de 2026 e estima o R efetivo.
3. **Vacinação por idade:** faixas do Ministério da Saúde (0–4, 5–14, 15–49, 50–64, 65+) e cobertura real de 2026 no Recife, comparada com a meta de 90% e com a vacinação só de crianças ou só de quem tem 50 anos ou mais.
4. **Casos graves (SRAG):** cada faixa etária tem um compartimento de hospitalizados, calibrado com os casos de 2026.

## Principais resultados

- O surto de 2026 cresceu com R efetivo de **1,58** (IC 95%: 1,48 a 1,68), e o de 2021–22, com **1,88**.
- As maiores taxas de SRAG por influenza A estão entre as **crianças de 0 a 4 anos** e os **idosos de 65 anos ou mais**.
- A cobertura vacinal de 2026 reduz os casos de SRAG em 20%, e a meta de 90%, em 40%.
- Os casos graves se concentram em 3 a 4 semanas, tanto no modelo quanto nos dados reais.

## Fontes de dados

- **SRAG:** Ministério da Saúde, SIVEP-Gripe, dados agregados em <https://gitlab.com/cgcovid/dados-publicos>, até a semana 48 de 2026.
- **População:** IBGE, Censo 2022 (1.488.920 habitantes).
- **Cobertura vacinal:** Prefeitura do Recife, agosto de 2026.

Na aba "Completo" das planilhas, cada linha aparece de novo com UF = "BR". O script usa só as linhas de PE para não contar os casos em dobro.
