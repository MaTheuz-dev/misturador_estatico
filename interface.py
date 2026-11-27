"""
interface_simples.py  -  Versão enxuta para apresentação
Uso:  python interface_simples.py
Requer: misturador_fd.py na mesma pasta + numpy, scipy, matplotlib

O erro é calculado para QUALQUER combinação de temperaturas:
  erro = |T_experimental - T_simulada| / T_experimental * 100   (definição do artigo)
Basta informar a T experimental medida naquelas condições.
Se o campo ficar vazio, mostra só a temperatura simulada e o balanço de energia.
"""
import threading
import queue
import tkinter as tk
from tkinter import ttk

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from misturador_fd import Params, solve

# Valores do artigo (Rocha e Silveira, 2012)
T_CFX = 42.0
ART = dict(dh=0.30, D=8.855e-3, T_hot=80.0, T_cold=5.0, T_exp=40.0)

# (atributo, rótulo)
CAMPOS = [
    ("dh", "Desnível Δh [m]"),
    ("D", "Diâmetro D [m]"),
    ("T_hot", "T quente [°C]"),
    ("T_cold", "T fria [°C]"),
    ("T_exp", "T experimental [°C]"),
]

FONTE = ("", 12)


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Misturador estático - volumes finitos")
        self.geometry("1150x720")
        self.vars = {}
        self.q = queue.Queue()
        self.busy = False

        left = ttk.Frame(self, padding=12)
        left.pack(side="left", fill="y")
        right = ttk.Frame(self, padding=4)
        right.pack(side="left", fill="both", expand=True)

        ttk.Label(left, text="Condições", font=("", 13, "bold")).grid(
            row=0, column=0, columnspan=2, sticky="w", pady=(0, 6))
        for i, (key, label) in enumerate(CAMPOS, start=1):
            ttk.Label(left, text=label, font=FONTE).grid(row=i, column=0, sticky="w", pady=3)
            v = tk.StringVar(value=str(ART[key]))
            self.vars[key] = v
            ttk.Entry(left, textvariable=v, width=10, font=FONTE).grid(row=i, column=1, padx=6)

        row = len(CAMPOS) + 1
        ttk.Label(left, text="(T experimental vazia = sem erro)", foreground="#777",
                  font=("", 9)).grid(row=row, column=0, columnspan=2, sticky="w")
        bf = ttk.Frame(left)
        bf.grid(row=row + 1, column=0, columnspan=2, pady=10, sticky="w")
        self.b_sim = ttk.Button(bf, text="Simular", command=self.simular)
        self.b_sim.pack(side="left", padx=2)
        ttk.Button(bf, text="Padrão do artigo", command=self.padrao).pack(side="left", padx=2)

        self.status = ttk.Label(left, text="", foreground="#555")
        self.status.grid(row=row + 2, column=0, columnspan=2, sticky="w")

        self.res = ttk.Label(left, text="", font=("Courier", 12), justify="left")
        self.res.grid(row=row + 3, column=0, columnspan=2, sticky="w", pady=10)

        self.fig = Figure(figsize=(8, 6.5), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        for v in self.vars.values():
            v.trace_add("write", self.marcar_desatualizado)
        self.bind("<Return>", lambda e: self.simular())

        self.after(100, self.poll)
        self.simular()

    # ------------------------------------------------------------------
    def marcar_desatualizado(self, *_):
        if not self.busy and self.res.cget("text"):
            self.status.config(text="⚠ valores alterados: clique em Simular", foreground="#c0392b")

    def params(self):
        """Devolve (Params, tem_exp). T experimental vazia => sem cálculo de erro."""
        kw, tem_exp = {}, True
        for k, v in self.vars.items():
            s = v.get().strip().replace(",", ".")
            if k == "T_exp" and s == "":
                tem_exp = False
                continue
            kw[k] = float(s)
        if tem_exp and kw["T_exp"] == 0:
            raise ValueError("T experimental não pode ser 0")
        return Params(**kw), tem_exp

    def padrao(self):
        for key, val in ART.items():
            self.vars[key].set(str(val))
        self.simular()

    def simular(self):
        if self.busy:
            return
        try:
            p, tem_exp = self.params()
        except ValueError:
            self.status.config(text="valor inválido em algum campo")
            return
        self.busy = True
        self.b_sim.state(["disabled"])
        self.status.config(text="calculando...", foreground="#555")

        def work():
            try:
                self.q.put(("ok", (solve(p), tem_exp)))
            except Exception as ex:
                self.q.put(("err", repr(ex)))
        threading.Thread(target=work, daemon=True).start()

    def poll(self):
        try:
            while True:
                kind, data = self.q.get_nowait()
                self.busy = False
                self.b_sim.state(["!disabled"])
                if kind == "ok":
                    self.status.config(text="", foreground="#555")
                    self.mostrar(*data)
                else:
                    self.status.config(text="erro: " + data)
        except queue.Empty:
            pass
        self.after(100, self.poll)

    def mostrar(self, r, tem_exp):
        p = r.p
        art = eh_artigo(p)
        linhas = [
            f"Simulado: {p.T_hot:g} °C (quente) e {p.T_cold:g} °C (fria)",
            "",
            f"ṁ quente = {r.m_hot:.4f} kg/s",
            f"ṁ frio   = {r.m_cold:.4f} kg/s",
            "",
            f"T saída (simulação)  = {r.T_out:.2f} °C",
            f"T balanço de energia = {r.T_balanco:.2f} °C",
        ]
        if tem_exp:
            linhas += ["",
                       f"T experimental       = {p.T_exp:.1f} °C",
                       f"Erro desta simulação = {r.err_C:.2f} %"]
        if art:
            linhas += ["", f"T artigo (CFX)       = {T_CFX:.1f} °C"]
            if tem_exp:
                linhas.append(f"Erro do artigo       = {abs(T_CFX - p.T_exp) / p.T_exp * 100:.2f} %")
        elif tem_exp:
            linhas += ["", "(confira se a T experimental", " é das mesmas condições)"]
        self.res.config(text="\n".join(linhas))
        desenhar(self.fig, r, tem_exp, art)
        self.canvas.draw_idle()


def eh_artigo(p):
    """True se as condições são as do artigo (só então o resultado do CFX vale)."""
    return all(abs(getattr(p, k) - ART[k]) < 1e-9 for k in ("dh", "D", "T_hot", "T_cold"))


# ----------------------------------------------------------------------
def desenhar(fig, r, tem_exp, art):
    """Dois gráficos: campo de temperatura com linhas de corrente e comparação."""
    fig.clear()
    p = r.p
    gs = fig.add_gridspec(2, 1, height_ratios=[1.7, 1], hspace=0.45)

    # 1) campo de temperatura + linhas de corrente
    ax1 = fig.add_subplot(gs[0])
    X, Y = np.meshgrid(r.x_psi * 1e3, r.y_psi * 1e3, indexing="ij")
    pc = ax1.pcolormesh(X, Y, np.ma.masked_invalid(r.T), cmap="coolwarm",
                        vmin=min(p.T_cold, p.T_hot), vmax=max(p.T_cold, p.T_hot), shading="flat")
    f = np.pad(r.fluid, 1)
    dentro = f[:-1, :-1] | f[1:, :-1] | f[:-1, 1:] | f[1:, 1:]
    ax1.contour(X, Y, np.ma.masked_where(~dentro, r.psi), levels=18,
                colors="k", linewidths=0.5, alpha=0.6)
    ax1.set_aspect("equal")
    ax1.set_xlabel("x [mm]")
    ax1.set_ylabel("y [mm]")
    ax1.set_title("Temperatura [°C] e linhas de corrente", fontsize=13)
    cb = fig.colorbar(pc, ax=ax1, shrink=0.8)
    cb.ax.axhline(r.T_out, color="k", lw=3)      # marca a T de saída na escala de cores

    # caixas coloridas na região vazia do T: quente, fria e a mistura na saída
    W, y_min, D = r.x_psi[-1] * 1e3, r.y_psi[0] * 1e3, p.D * 1e3   # em mm, como o gráfico
    def caixa(T, texto, xy, xytext=None):
        cor = pc.cmap(pc.norm(T))
        lum = 0.299 * cor[0] + 0.587 * cor[1] + 0.114 * cor[2]
        kw = dict(ha="center", va="center", fontsize=10, fontweight="bold",
                  color="white" if lum < 0.55 else "black",
                  bbox=dict(boxstyle="round,pad=0.4", fc=cor, ec="k", lw=1))
        if xytext is None:
            ax1.text(xy[0], xy[1], texto, **kw)
        else:
            ax1.annotate(texto, xy=xytext, xytext=xy,
                         arrowprops=dict(arrowstyle="->", lw=1.8), **kw)
    caixa(p.T_hot, f"Água quente\n{p.T_hot:g} °C", ((W - D) / 4, 0.35 * y_min))
    caixa(p.T_cold, f"Água fria\n{p.T_cold:g} °C", ((3 * W + D) / 4, 0.25 * y_min))
    caixa(r.T_out, f"Saída (média)\n{r.T_out:.1f} °C", ((3 * W + D) / 4, 0.75 * y_min),
          xytext=(W / 2 + D / 2, 0.93 * y_min))

    # 2) comparação da temperatura de saída (só barras que fazem sentido)
    nomes, vals, cores, erros = [], [], [], []
    if tem_exp:
        nomes.append("Experimento"); vals.append(p.T_exp); cores.append("#c0392b"); erros.append(None)
    if art:
        nomes.append("CFX (artigo)"); vals.append(T_CFX); cores.append("#7f8c8d")
        erros.append(abs(T_CFX - p.T_exp) / p.T_exp * 100 if tem_exp else None)
    nomes.append("Este trabalho"); vals.append(r.T_out); cores.append("#2980b9")    
    erros.append(r.err_C if tem_exp else None)

    ax2 = fig.add_subplot(gs[1])
    barras = ax2.bar(nomes, vals, color=cores)
    for b, e in zip(barras, erros):
        txt = f"{b.get_height():.1f} °C" + ("" if e is None else f"\nerro {e:.1f} %")
        ax2.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.01 * max(vals), txt,
                 ha="center", fontsize=10)
    ax2.set_ylim(0, max(vals) * 1.35)
    ax2.set_ylabel("T saída [°C]")
    ax2.set_title("Temperatura de saída", fontsize=13)


if __name__ == "__main__":
    App().mainloop()