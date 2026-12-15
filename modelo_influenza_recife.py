"""
Influenza A no Recife: modelo SIR, vacinação por idade e casos graves (SRAG).
Dados reais: SIVEP-Gripe (Ministério da Saúde), repositório gitlab.com/cgcovid/dados-publicos,
extraídos para srag_recife_sivep.csv por extrair_sivep_recife.py.
Uso: python modelo_influenza_recife.py   (gera os gráficos na pasta "figuras")
Requer: numpy, scipy, pandas, matplotlib
"""
import os
import numpy as np
import pandas as pd
from scipy.integrate import odeint
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")          # salva em arquivo; apague esta linha para usar plt.show()
import matplotlib.pyplot as plt

os.makedirs("figuras", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e4e4e4", "axes.axisbelow": True})

# ---------------------------------------------------------------- 1. DADOS REAIS
# População do Recife por faixa de 5 anos (IBGE, Censo 2022): 0-4, 5-9, ..., 95-99, 100+
POP5 = [80947, 93275, 89504, 95331, 108788, 110525, 111506, 116312, 118769, 105430,
        100962, 93575, 81917, 63441, 47650, 31091, 20825, 11611, 5401, 1722, 338]
GRUPOS = ["0–4", "5–14", "15–49", "50–64", "65+"]          # faixas do Ministério da Saúde
Ni = np.array([POP5[0], sum(POP5[1:3]), sum(POP5[3:10]), sum(POP5[10:13]), sum(POP5[13:])], float)
N = Ni.sum()                                                # 1.488.920

# SRAG por influenza A em moradores do Recife (SIVEP-Gripe)
SIVEP = pd.read_csv("srag_recife_sivep.csv")
FLU = SIVEP[SIVEP.arq == "influenza_A_total"]
FAIXA_MS = {"< 2 anos": "0–4", "2 a 4 anos": "0–4", "5 a 14 anos": "5–14",
            "15 a 49 anos": "15–49", "50 a 64 anos": "50–64", "65 anos ou +": "65+"}
POR_IDADE = FLU.assign(g=FLU.faixa.map(FAIXA_MS)).groupby("g").casos.sum().reindex(GRUPOS).values
SEMANAL = FLU.groupby(["ano", "sem"]).casos.sum()
OBS_2026 = int(FLU[FLU.ano == 2026].casos.sum())

# Cobertura vacinal no Recife em agosto de 2026 (Prefeitura do Recife)
COB_CRIANCA, COB_IDOSO = 0.4414, 0.4379        # 6 meses a < 6 anos; 60 anos ou mais
F5ANOS = POP5[1] / 5 / Ni[1]                   # crianças de 5 anos dentro de 5–14
F60 = POP5[12] / Ni[3]                         # pessoas de 60–64 dentro de 50–64

# ---------------------------------------------------------------- 2. PARÂMETROS
GAMMA = 1 / 4        # recuperação: 4 dias transmitindo
BETA = 0.40          # transmissão: R0 = 0,40 / 0,25 = 1,6
DELTA = 1 / 7        # alta hospitalar: 7 dias internado (hipótese)
EV = 0.454           # efetividade da vacina contra influenza A (MMWR, 2025)
I0 = 10
t = np.linspace(0, 365, 3651)                  # passo de 0,1 dia
# Chance de SRAG notificada por infecção (p_i): proporcional à taxa de SRAG por
# habitante em cada idade (SIVEP 2019-2026); o nível é calibrado em 2026 (seção 4)
FORMA = POR_IDADE / Ni


# ---------------------------------------------------------------- 3. MODELOS
def sir(y, t, N, beta, gamma):
    S, I, R = y
    return -beta*S*I/N, beta*S*I/N - gamma*I, gamma*I


def sihr(y, t, beta, P):
    """SIR por idade + H (hospitalizados com SRAG)."""
    S, I, H, R = y.reshape(4, -1)
    novos = beta * S * I.sum() / N             # todas as idades se misturam igualmente
    return np.concatenate([-novos, novos - GAMMA*I, P*GAMMA*I - DELTA*H, (1-P)*GAMMA*I + DELTA*H])


def simular(cobertura, beta=BETA, P=None):
    """cobertura: fração vacinada em cada grupo de idade."""
    P = P_CAL if P is None else P
    protegidos = Ni * np.asarray(cobertura) * EV
    I = I0 * Ni / N
    S = Ni - protegidos - I
    y = odeint(sihr, np.concatenate([S, I, np.zeros(5), protegidos]), t, args=(beta, P))
    S_, I_, H_, R_ = [y[:, k*5:(k+1)*5] for k in range(4)]
    infect = S_[0] - S_ + I
    return dict(S=S_, I=I_, H=H_, R=R_, infect=infect, graves=P*(infect - I_))


VAC = {"Sem vacina":           [0, 0, 0, 0, 0],
       "Cobertura de 2026":    [COB_CRIANCA, COB_CRIANCA*F5ANOS, 0, COB_IDOSO*F60, COB_IDOSO],
       "Meta de 90%":          [.90, .90*F5ANOS, 0, .90*F60, .90],
       "90% só em 0–4 anos":   [.90, 0, 0, 0, 0],
       "90% só em 50+ anos":   [0, 0, 0, .90, .90]}

# Calibração do nível de p_i: o cenário "Cobertura de 2026" reproduz os casos de 2026
_g = simular(VAC["Cobertura de 2026"], P=FORMA)["graves"][-1].sum()
P_CAL = FORMA * OBS_2026 / _g


def ajustar_surto(obs):
    """Ajusta um SIR (gama fixo) aos casos semanais: devolve Reff, IC 95% e a curva."""
    n = len(obs)

    def curva(th):
        b = th[0]*GAMMA; tt = np.arange(0, 7*n + 200, .25)
        y = odeint(lambda y, _: [-b*y[0]*y[1], b*y[0]*y[1] - GAMMA*y[1]], [1-1e-7, 1e-7], tt)
        c = np.interp(np.arange(n+1)*7., tt - th[2], 1 - y[:, 0], left=0)
        return np.exp(th[1]) * np.diff(c)

    nll = lambda th: np.sum((m := curva(th)) - obs*np.log(m + 1e-9)) if 1 < th[0] < 4 else 1e9
    best = min((minimize(nll, [r, np.log(2*obs.sum()), t0], method="Nelder-Mead",
                         options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
                for r in (1.2, 1.5, 2, 2.5) for t0 in (-150, -100, -60, -30, 0, 30)), key=lambda o: o.fun)
    grade = np.linspace(1.05, 3.5, 250)
    perfil = np.array([minimize(lambda z: nll([r, *z]), best.x[1:], method="Nelder-Mead").fun for r in grade])
    ic = grade[perfil <= best.fun + 1.92]                  # perfil de verossimilhança
    return best.x[0], (ic.min(), ic.max()), curva(best.x)


def br(x, d=0):
    return f"{x:,.{d}f}".replace(",", "_").replace(".", ",").replace("_", ".")


AZUL, VERM, VERDE, CINZA, LARANJA, ROXO = "#2a78d6", "#c93636", "#17845c", "#8a8a8a", "#d9730d", "#7a5cc9"


def salvar(nome):
    plt.tight_layout(); plt.savefig(f"figuras/{nome}.png", dpi=200); plt.close()


def curvas(ax, beta, gamma, titulo, legenda=True):
    S, I, R = odeint(sir, (N - I0, I0, 0), t, args=(N, beta, gamma)).T
    k = I.argmax()
    ax.plot(t, S/1e3, color=AZUL, ls="--", label="Suscetíveis")
    ax.plot(t, I/1e3, color=VERM, lw=2.2, label="Infectados")
    ax.plot(t, R/1e3, color=VERDE, ls="-.", label="Removidos")
    ax.set_title(f"{titulo}\nR0 = {br(beta/gamma, 1)} | pico: dia {br(t[k], 1)}, {br(I[k])} infectados", fontsize=9)
    if legenda:
        ax.legend(fontsize=8, loc=(.76, .08))
    print(f"{titulo:28s} R0={beta/gamma:.2f} dia={t[k]:6.1f} S={S[k]:9.0f} I={I[k]:8.0f} ({I[k]/N:.2%}) "
          f"R={R[k]:8.0f} total={I[-1]+R[-1]:9.0f} ({(I[-1]+R[-1])/N:.2%})")


# ---------------------------------------------------------------- 4. RESULTADOS
if __name__ == "__main__":
    print("População:", dict(zip(GRUPOS, Ni.astype(int))), "N =", int(N))
    print("SRAG flu A 2019-2026 por idade:", dict(zip(GRUPOS, POR_IDADE)),
          "| por 100 mil:", np.round(POR_IDADE/Ni*1e5, 1))
    print("SRAG/ano:", FLU.groupby("ano").casos.sum().to_dict(), "| óbitos:", FLU.groupby("ano").obitos.sum().to_dict())
    print("p_i calibrado (por 100 mil infecções):", np.round(P_CAL*1e5, 2))

    # Fig. 1: série semanal real
    anos = range(2019, 2027)
    s = np.array([SEMANAL.get((a, w), 0) for a in anos for w in range(1, 53)])
    fig, ax = plt.subplots(figsize=(9, 3.2))
    ax.bar(np.arange(len(s)), s, width=1, color=AZUL)
    ax.set_xticks([52*i for i in range(8)], [str(a) for a in anos]); ax.grid(axis="x", visible=False)
    ax.set_xlim(-2, len(s)); ax.set_ylabel("Casos por semana"); ax.set_xlabel("Semana epidemiológica de início dos sintomas")
    for x, txt in ((52*2+50, "H3N2\n2021–22"), (52*7+7, "2026")):
        ax.annotate(txt, (x, s[x-3:x+3].max()), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8)
    ax.margins(y=.15); salvar("fig1_serie_sivep")

    # Fig. 2: taxa por idade
    fig, ax = plt.subplots(figsize=(6.5, 3.2)); taxa = POR_IDADE/Ni*1e5
    b = ax.bar(GRUPOS, taxa, color=AZUL, width=.6); ax.bar_label(b, [br(v, 1) for v in taxa], padding=2, fontsize=9)
    ax.set_xlabel("Idade (anos)"); ax.set_ylabel("Casos por 100 mil hab."); ax.grid(axis="x", visible=False); ax.margins(y=.15)
    salvar("fig2_idade_sivep")

    # Fig. 3: calibração com os dois surtos
    surtos = {"Surto de 2021–22 (H3N2)": [(2021, w) for w in range(40, 53)] + [(2022, w) for w in range(1, 9)],
              "Surto de 2026": [(2026, w) for w in range(1, 21)]}
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    for ax, (nome, pares) in zip(axs, surtos.items()):
        obs = np.array([SEMANAL.get(p, 0) for p in pares]); Reff, ic, m = ajustar_surto(obs)
        x = np.arange(len(obs)); rot = [f"{w}" for _, w in pares]
        ax.bar(x, obs, color="#b9d3f2", width=.8, label="SIVEP-Gripe")
        ax.plot(x, m, color=VERM, lw=2, marker="o", ms=3, label="SIR ajustado")
        ax.set_xticks(x[::2], rot[::2], fontsize=8); ax.set_xlabel("Semana epidemiológica")
        ax.set_title(f"{nome}\nR efetivo = {br(Reff, 2)} (IC 95%: {br(ic[0], 2)} a {br(ic[1], 2)})", fontsize=9)
        ax.grid(axis="x", visible=False); ax.legend(fontsize=8, loc="upper left")
        mx = obs.max(); crit = obs >= mx/2
        print(f"{nome}: casos={obs.sum()} Reff={Reff:.3f} IC={ic[0]:.2f}-{ic[1]:.2f} | semanas críticas="
              f"{[rot[i] for i in np.where(crit)[0]]} fração={obs[crit].sum()/obs.sum():.3f} pico={mx}")
    axs[0].set_ylabel("Casos de SRAG por semana"); salvar("fig3_calibracao")

    # Fig. 4: cenário base; Fig. 5: seis cenários
    fig, ax = plt.subplots(figsize=(7.5, 3.5)); curvas(ax, .40, .25, "Cenário base")
    ax.set_xlabel("Dias"); ax.set_ylabel("População (milhares)"); salvar("fig4_base")
    cen = [("1. Taxas iguais", .25, .25), ("2. Subcrítico", .15, .25), ("3. Alta transmissão", .60, .25),
           ("4. Transmissão reduzida", .30, .25), ("5. Recuperação rápida", .40, .40), ("6. Recuperação lenta", .40, .125)]
    fig, axs = plt.subplots(3, 2, figsize=(9, 8.5), sharex=True, sharey=True)
    for k, (ax, (nome, b_, g)) in enumerate(zip(axs.flat, cen)):
        curvas(ax, b_, g, nome, legenda=(k == 0))
    for ax in axs[-1]: ax.set_xlabel("Dias")
    for ax in axs[:, 0]: ax.set_ylabel("População (milhares)")
    salvar("fig5_cenarios")

    # Vacinação
    for beta in (BETA, 1.28*GAMMA):
        print(f"\n=== Vacinação, R0 = {beta/GAMMA:.2f} ===")
        res = {n: simular(c, beta) for n, c in VAC.items()}
        for n, r in res.items():
            I, H = r["I"].sum(1), r["H"].sum(1)
            print(f"{n:20s} vacinados={Ni@np.array(VAC[n]):8.0f} picoI={I.max():8.0f} dia={t[I.argmax()]:5.1f} "
                  f"infect={r['infect'][-1].sum():8.0f} srag={r['graves'][-1].sum():6.1f} picoH={H.max():5.2f} "
                  f"diaH={t[H.argmax()]:5.1f} | srag/idade {r['graves'][-1].round(1)}")
        if beta == BETA:
            RES = res
    base = RES["Sem vacina"]

    # Fig. 6: internados por dia
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    est = {"Sem vacina": (CINZA, "-"), "Cobertura de 2026": (LARANJA, "-"), "Meta de 90%": (AZUL, "-"),
           "90% só em 0–4 anos": (VERDE, "--"), "90% só em 50+ anos": (VERM, "--")}
    for n, r in RES.items():
        ax.plot(t, r["H"].sum(1), color=est[n][0], ls=est[n][1], lw=2, label=n)
    ax.set_xlim(30, 200); ax.set_ylim(0); ax.set_xlabel("Dias")
    ax.set_ylabel("Internados com SRAG ao mesmo tempo"); ax.legend(fontsize=8); salvar("fig6_internados_vacina")

    # Fig. 7: novos casos graves por semana e idade, com o surto real de 2026
    sem = np.arange(0, 365, 7); idx = (sem*10).astype(int)
    ng = np.diff(RES["Cobertura de 2026"]["graves"][idx], axis=0); tot = ng.sum(1)
    crit = np.where(tot >= tot.max()/2)[0]; x = np.arange(1, len(tot)+1)
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    ax.axvspan(x[crit[0]]-.5, x[crit[-1]]+.5, color="#f4e3c8", zorder=0,
               label=f"Período crítico do modelo (semanas {x[crit[0]]} a {x[crit[-1]]})")
    cores = [VERDE, "#9bd1b8", LARANJA, ROXO, AZUL]; baixo = np.zeros(len(tot))
    for j in range(5)[::-1]:
        ax.bar(x, ng[:, j], bottom=baixo, color=cores[j], width=.85, edgecolor="white", lw=.5, label=f"{GRUPOS[j]} anos")
        baixo += ng[:, j]
    real = np.array([SEMANAL.get((2026, w), 0) for w in range(1, 21)]); k = x[tot.argmax()] - (real.argmax()+1)
    ax.plot(np.arange(1, 21) + k, real, "k-o", ms=3.5, lw=1.4, label="Surto real de 2026 (picos alinhados)")
    ax.set_xlim(3, 28); ax.set_ylim(0, max(tot.max(), real.max())*1.12); ax.set_xlabel("Semana da simulação")
    ax.set_ylabel("Novos casos de SRAG por semana"); ax.grid(axis="x", visible=False)
    h, l = ax.get_legend_handles_labels(); ax.legend(h[::-1], l[::-1], fontsize=7.5, loc="upper right")
    salvar("fig7_srag_semanal")
    print(f"\nPeríodo crítico do modelo: semanas {x[crit[0]]} a {x[crit[-1]]} | fração {tot[crit].sum()/tot.sum():.3f} "
          f"| pico semanal {tot.max():.1f} na semana {x[tot.argmax()]}")
    g26 = RES["Cobertura de 2026"]["graves"][-1]
    print("Participação no modelo:", np.round(g26/g26.sum(), 3), "| real 2026:",
          FLU[FLU.ano == 2026].assign(g=lambda d: d.faixa.map(FAIXA_MS)).groupby("g").casos.sum().reindex(GRUPOS).values)

    # Fig. 8: evitados por idade
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6)); xx = np.arange(5)
    for ax, chave, tit in ((axs[0], "infect", "Infecções evitadas"), (axs[1], "graves", "Casos de SRAG evitados")):
        for j, (n, c) in enumerate((("Cobertura de 2026", LARANJA), ("Meta de 90%", AZUL))):
            ev = base[chave][-1] - RES[n][chave][-1]; pct = ev/base[chave][-1]*100
            fmt = (lambda v: f"{br(v/1e3, 1)} mil") if chave == "infect" else (lambda v: br(v, 1))
            b = ax.bar(xx + (j-.5)*.4, ev, .37, color=c, label=n)
            ax.bar_label(b, [fmt(v) for v in ev], fontsize=6.5, padding=2)
            print(tit, n, np.round(ev, 1), "| redução %:", np.round(pct, 1))
        ax.set_xticks(xx, GRUPOS); ax.set_title(tit, fontsize=10); ax.set_xlabel("Idade (anos)")
        ax.grid(axis="x", visible=False); ax.margins(y=.12); ax.yaxis.set_major_formatter(lambda v, _: br(v))
    axs[0].set_ylabel("Pessoas, em relação a sem vacina"); axs[0].legend(fontsize=8, loc="upper left")
    salvar("fig8_evitados_idade")

    # Fig. 9: ponto crítico de cobertura
    cob = np.linspace(0, 1, 41); fig, ax = plt.subplots(figsize=(7.5, 3.8))
    for R0, c in ((1.6, VERM), (1.28, AZUL)):
        tam = [simular([v]*5, R0*GAMMA)["infect"][-1].sum()/N*100 for v in cob]; vc = (1 - 1/R0)/EV
        ax.plot(cob*100, tam, color=c, lw=2, label=f"R0 = {br(R0, 2)}")
        ax.plot(vc*100, 0, "o", color=c, ms=9, mec="white", clip_on=False, zorder=5)
        ax.annotate(f"{br(vc*100, 1)}%", (vc*100, 0), xytext=(0, 12), textcoords="offset points", ha="center")
        print(f"Cobertura crítica (R0={R0}): {vc:.3%}")
    ax.set_xlabel("Cobertura vacinal em todas as idades (%)"); ax.set_ylabel("População infectada em 365 dias (%)")
    ax.set_ylim(0); ax.legend(); salvar("fig9_ponto_critico")

    for r in RES.values():
        assert np.allclose(r["S"].sum(1)+r["I"].sum(1)+r["H"].sum(1)+r["R"].sum(1), N)
