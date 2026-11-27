"""
misturador_fd.py  -  Núcleo numérico
====================================
Refaz, em Python e por volumes finitos, o caso "Misturador estático"
do artigo de Rocha e Silveira (Rev. Bras. Ens. Fís. 34(3), 4306, 2012),
originalmente resolvido no Ansys-CFX (também volumes finitos).

Princípios do artigo que foram mantidos
---------------------------------------
* Só a região central do "T" é simulada (Figs. 10 e 11 do artigo).
* Vazões de entrada vindas de Bernoulli:  V2 = sqrt(2 g Δh),  Q = A V2,
  ṁ_quente = Q / (2 v_quente),  ṁ_frio = Q / (2 v_frio)   (Eq. 2 e seguintes).
* Duas entradas opostas (80 °C e 5 °C), uma saída pela perna vertical.
* Turbulência representada por viscosidade/difusividade efetiva (o artigo usa k-ε).
* Temperatura de saída = média ponderada pelo fluxo (como no artigo).
* Erro relativo = |T_exp - T_sim| / T_exp * 100  (como no artigo).

Modelo (2D, plano do T)
-----------------------
* Escoamento: volumes finitos em malha deslocada (velocidades nas faces, pressão
  nos centros das células), advecção upwind de 1ª ordem, difusão com viscosidade
  efetiva e acoplamento pressão-velocidade por passo fracionado (projeção).
  A equação de Poisson da pressão tem matriz constante e é resolvida por LU.
* Temperatura: advecção-difusão em forma de balanço de fluxos por célula, com os
  fluxos de massa vindos das faces do escoamento (divergente nulo).
* Regime permanente obtido por avanço pseudo-temporal explícito.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

G = 9.81

# --------------------------------------------------------------------------
# Propriedades da água (tabela, interpolação linear)
# --------------------------------------------------------------------------
_T = np.array([0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90], float)
_RHO = np.array([999.8, 999.9, 999.7, 998.2, 995.7, 992.2, 988.0, 983.2, 977.8, 971.8, 965.3])
_MU = np.array([1.787, 1.519, 1.307, 1.002, 0.797, 0.653, 0.547, 0.467, 0.404, 0.355, 0.315]) * 1e-3
_CP = np.array([4217, 4205, 4194, 4182, 4178, 4179, 4181, 4185, 4190, 4197, 4205], float)
_K = np.array([0.561, 0.571, 0.580, 0.598, 0.615, 0.631, 0.644, 0.654, 0.662, 0.670, 0.676])


def props(T):
    """(rho, mu, cp, k) da água a T [°C]."""
    return tuple(float(np.interp(T, _T, v)) for v in (_RHO, _MU, _CP, _K))


# --------------------------------------------------------------------------
# Parâmetros
# --------------------------------------------------------------------------
@dataclass
class Params:
    # --- dados do artigo ---
    dh: float = 0.30          # m   desnível de Bernoulli (V2 = 2,426 m/s  =>  Δh = 0,30 m)
    D: float = 8.855e-3       # m   diâmetro (obtido de Q = A V2 com Q = 1,49388e-4 m³/s)
    T_hot: float = 80.0       # °C
    T_cold: float = 5.0       # °C
    T_exp: float = 40.0       # °C  resultado experimental do artigo
    # --- modelo ---
    fator_quente: float = 1.0  # multiplica a vazão quente (1 = artigo)
    ct: float = 0.01           # ν_t = ct * U_saída * D   (turbulência efetiva; Re_ef ≈ 1/ct)
    Pr_t: float = 0.9          # Prandtl turbulento
    h_loss: float = 0.0        # W/m²K  perda de calor pela parede (0 = adiabático, como no artigo)
    T_amb: float = 28.0        # °C
    # --- malha ---
    n: int = 8                 # células por diâmetro
    Lh_D: float = 4.0          # comprimento de cada braço horizontal, em diâmetros
    Lv_D: float = 6.0          # comprimento da perna vertical, em diâmetros
    # --- solver ---
    tol: float = 3e-2          # variação relativa de u por escala difusiva
    max_steps: int = 8000


@dataclass
class Result:
    p: Params
    h: float
    x_psi: np.ndarray
    y_psi: np.ndarray
    psi: np.ndarray
    x_c: np.ndarray
    y_c: np.ndarray
    T: np.ndarray                 # (NX, NY) com NaN fora do domínio
    fluid: np.ndarray
    x_out: np.ndarray
    T_out_cells: np.ndarray
    # grandezas
    m_hot: float = 0.0
    m_cold: float = 0.0
    V2: float = 0.0
    Q: float = 0.0
    U_hot: float = 0.0
    U_cold: float = 0.0
    Re_out: float = 0.0
    Re_ef: float = 0.0
    T_out: float = 0.0
    T_out_arit: float = 0.0
    T_balanco: float = 0.0
    sigma: float = 0.0
    MI: float = 0.0
    err_C: float = 0.0
    err_K: float = 0.0
    steps: int = 0
    converged: bool = False


# --------------------------------------------------------------------------
# Solver
# --------------------------------------------------------------------------
def solve(p: Params, progress=None, stop=None) -> Result:
    """Resolve o escoamento (projeção, volumes finitos) e depois a temperatura."""
    n = int(p.n)
    m = int(round(p.Lh_D * n))
    Lv = int(round(p.Lv_D * n))
    h = p.D / n
    H = h * h
    NX, NY = 2 * m + n, Lv + n
    J0 = Lv

    Tm = 0.5 * (p.T_hot + p.T_cold)
    rho, mu, cp, kk = props(Tm)
    nu, alpha = mu / rho, kk / (rho * cp)

    A = np.pi * p.D ** 2 / 4
    V2 = np.sqrt(2 * G * p.dh)
    Q = A * V2
    m_hot = 0.5 * Q * props(p.T_hot)[0] * p.fator_quente
    m_cold = 0.5 * Q * props(p.T_cold)[0]
    Uh, Uc = m_hot / (rho * A), m_cold / (rho * A)
    Uo = Uh + Uc
    nu_t = p.ct * Uo * p.D
    nue = nu + nu_t
    ale = alpha + nu_t / p.Pr_t

    # ---- células e faces ----
    fluid = np.zeros((NX, NY), bool)
    fluid[:, J0:] = True
    fluid[m:m + n, :J0] = True
    fp = np.zeros((NX + 2, NY + 2), bool)
    fp[1:-1, 1:-1] = fluid
    L, R = fp[0:NX + 1, 1:NY + 1], fp[1:NX + 2, 1:NY + 1]
    tu = np.zeros((NX + 1, NY), np.int8)       # 0 inexistente, 1 incógnita, 2 fixa
    tu[L & R] = 1
    tu[L ^ R] = 2
    u = np.zeros((NX + 1, NY))
    u[0, :] = np.where(tu[0, :] == 2, Uh, 0.0)
    u[NX, :] = np.where(tu[NX, :] == 2, -Uc, 0.0)
    B, T_ = fp[1:NX + 1, 0:NY + 1], fp[1:NX + 1, 1:NY + 2]
    tv = np.zeros((NX, NY + 1), np.int8)
    tv[B & T_] = 1
    out = T_ & ~B
    out[:, 1:] = False
    tv[out] = 1
    tv[(B ^ T_) & ~out] = 2
    v = np.zeros((NX, NY + 1))

    # ---- Poisson da pressão: matriz constante, LU uma única vez ----
    cnt = ((tu[1:, :] == 1).astype(int) + (tu[:-1, :] == 1) + (tv[:, 1:] == 1) + (tv[:, :-1] == 1))
    cid = -np.ones((NX, NY), int)
    ci, cj = np.nonzero(fluid)
    cid[ci, cj] = np.arange(len(ci))
    rows, cols = [np.arange(len(ci))], [np.arange(len(ci))]
    vals = [cnt[ci, cj].astype(float)]
    for di, dj, mask in ((1, 0, tu[1:, :] == 1), (-1, 0, tu[:-1, :] == 1),
                         (0, 1, tv[:, 1:] == 1), (0, -1, (tv[:, :-1] == 1) & (np.arange(NY)[None, :] > 0))):
        sel = mask[ci, cj]
        rows.append(np.arange(len(ci))[sel])
        cols.append(cid[ci[sel] + di, cj[sel] + dj])
        vals.append(-np.ones(sel.sum()))
    lu = spla.splu(sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                 shape=(len(ci), len(ci))))
    jj = np.arange(NY)[None, :]
    ii = np.arange(NX)[:, None]
    mu_mask = tu[1:NX, :] == 1
    mv_mask = tv[:, 0:NY] == 1
    ue_exist = np.zeros((NX - 1, NY + 2), bool)
    ue_exist[:, 1:-1] = tu[1:NX, :] > 0
    ve_exist = np.zeros((NX + 2, NY), bool)
    ve_exist[1:-1] = tv[:, 0:NY] > 0

    def project(us, vs, dt):
        div = (us[1:, :] - us[:-1, :] + vs[:, 1:] - vs[:, :-1]) / h / dt
        phi = np.zeros((NX, NY))
        phi[ci, cj] = lu.solve(-H * div[ci, cj])
        un = us.copy()
        un[1:NX, :] = np.where(mu_mask, us[1:NX, :] - dt * (phi[1:NX, :] - phi[0:NX - 1, :]) / h, us[1:NX, :])
        gv = np.empty((NX, NY))
        gv[:, 0] = phi[:, 0]                       # saída: φ = 0 fora do domínio
        gv[:, 1:] = phi[:, 1:] - phi[:, :-1]
        vn = vs.copy()
        vn[:, 0:NY] = np.where(mv_mask, vs[:, 0:NY] - dt * gv / h, vs[:, 0:NY])
        return un, vn

    def momentum(u, v, dt):
        uc, ue, uw = u[1:NX, :], u[2:NX + 1, :], u[0:NX - 1, :]
        upad = np.zeros((NX - 1, NY + 2)); upad[:, 1:-1] = uc
        un = np.where(ue_exist[:, 2:], upad[:, 2:], -uc)
        us = np.where(ue_exist[:, :-2], upad[:, :-2], np.where(jj == 0, uc, -uc))
        vn = .5 * (v[1:NX, 1:NY + 1] + v[0:NX - 1, 1:NY + 1])
        vsd = .5 * (v[1:NX, 0:NY] + v[0:NX - 1, 0:NY])
        Fe, Fw = .5 * (uc + ue), .5 * (uw + uc)
        adv = (Fe * np.where(Fe > 0, uc, ue) - Fw * np.where(Fw > 0, uw, uc)
               + vn * np.where(vn > 0, uc, un) - vsd * np.where(vsd > 0, us, uc)) / h
        ustar = u.copy()
        ustar[1:NX, :] = np.where(mu_mask, uc + dt * (-adv + nue * (ue + uw + un + us - 4 * uc) / H), uc)
        vc, vN = v[:, 0:NY], v[:, 1:NY + 1]
        vS = np.concatenate([vc[:, :1], v[:, 0:NY - 1]], axis=1)
        vpad = np.zeros((NX + 2, NY)); vpad[1:-1] = vc
        vE = np.where(ve_exist[2:], vpad[2:], np.where(ii == NX - 1, 0.0, -vc))
        vW = np.where(ve_exist[:-2], vpad[:-2], np.where(ii == 0, 0.0, -vc))
        um = np.concatenate([u[:, :1], u[:, :-1]], axis=1)
        ue_, uw_ = .5 * (um[1:NX + 1] + u[1:NX + 1]), .5 * (um[0:NX] + u[0:NX])
        Gn, Gs = .5 * (vc + vN), .5 * (vS + vc)
        advv = (ue_ * np.where(ue_ > 0, vc, vE) - uw_ * np.where(uw_ > 0, vW, vc)
                + Gn * np.where(Gn > 0, vc, vN) - Gs * np.where(Gs > 0, vS, vc)) / h
        vstar = v.copy()
        vstar[:, 0:NY] = np.where(mv_mask, vc + dt * (-advv + nue * (vE + vW + vN + vS - 4 * vc) / H), vc)
        return ustar, vstar

    # ---- avanço pseudo-temporal até o regime permanente ----
    steps, converged, dt, tacc = 0, False, 1e-4, 0.0
    tau = p.D ** 2 / nue
    old = u.copy()
    while steps < p.max_steps:
        if stop is not None and stop():
            break
        if steps % 100 == 0:
            a = max(Uo, np.abs(u).max())
            dt = 0.4 / (4 * nue / H + (a + np.abs(v).max()) / h)
        us, vs = momentum(u, v, dt)
        u, v = project(us, vs, dt)
        tacc += dt
        steps += 1
        if steps % 100 == 0:
            d = np.abs(u - old).max() / Uo / (tacc / tau)
            old = u.copy()
            if progress:
                progress(min(0.9, steps / 8000), f"escoamento: passo {steps}")
            if steps >= 600 and d < p.tol:
                converged = True
                break
            tacc = 0.0

    # ---- Temperatura: balanço de fluxos por célula, upwind ----
    N = len(ci)
    fluidp = fp
    diag = np.zeros(N)
    rhs = np.zeros(N)
    r_, c_, v_ = [], [], []
    for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        if di == 1:
            fo = u[ci + 1, cj] * h
        elif di == -1:
            fo = -u[ci, cj] * h
        elif dj == 1:
            fo = v[ci, cj + 1] * h
        else:
            fo = -v[ci, cj] * h
        nbf = fluidp[ci + 1 + di, cj + 1 + dj]
        diag += np.where(fo > 0, fo, 0.0)
        sel = nbf & (fo < 0)
        r_.append(np.arange(N)[sel]); c_.append(cid[ci[sel] + di, cj[sel] + dj]); v_.append(fo[sel])
        diag += np.where(nbf, ale, 0.0)
        r_.append(np.arange(N)[nbf]); c_.append(cid[ci[nbf] + di, cj[nbf] + dj]); v_.append(-ale * np.ones(nbf.sum()))
        selin = (~nbf) & (fo < 0)
        Tin = np.where(ci + di < 0, p.T_hot, p.T_cold)
        rhs[selin] += -fo[selin] * Tin[selin]
    kl = 4 * p.h_loss / (rho * cp * p.D)
    diag += kl * H
    rhs += kl * H * p.T_amb
    r_.append(np.arange(N)); c_.append(np.arange(N)); v_.append(diag)
    Tsol = spla.spsolve(sp.csc_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=(N, N)), rhs)
    T = np.full((NX, NY), np.nan)
    T[ci, cj] = Tsol

    # ---- pós-processamento ----
    io = np.arange(m, m + n)
    f_out = -v[io, 0] * h
    T_oc = T[io, 0]
    T_out = float(np.sum(f_out * T_oc) / np.sum(f_out))
    sigma = float(np.sqrt(np.sum(f_out * (T_oc - T_out) ** 2) / np.sum(f_out)))
    phi_h = Uh / Uo
    sigma0 = abs(p.T_hot - p.T_cold) * np.sqrt(phi_h * (1 - phi_h))
    MI = 1 - sigma / sigma0 if sigma0 > 0 else 1.0
    T_bal = (m_hot * p.T_hot + m_cold * p.T_cold) / (m_hot + m_cold)
    psi = np.zeros((NX + 1, NY + 1))
    psi[:, :NY] = -np.cumsum(u[:, ::-1], axis=1)[:, ::-1] * h      # u = dψ/dy, ψ = 0 na parede superior

    r = Result(
        p=p, h=h,
        x_psi=np.arange(NX + 1) * h, y_psi=(np.arange(NY + 1) - J0) * h, psi=psi,
        x_c=(np.arange(NX) + 0.5) * h, y_c=(np.arange(NY) + 0.5 - J0) * h,
        T=T, fluid=fluid, x_out=(io + 0.5) * h - m * h, T_out_cells=T_oc,
        m_hot=m_hot, m_cold=m_cold, V2=V2, Q=Q, U_hot=Uh, U_cold=Uc,
        Re_out=Uo * p.D / nu, Re_ef=Uo * p.D / nue,
        T_out=T_out, T_out_arit=float(np.mean(T_oc)), T_balanco=T_bal, sigma=sigma, MI=MI,
        err_C=abs(p.T_exp - T_out) / p.T_exp * 100,
        err_K=abs(p.T_exp - T_out) / (p.T_exp + 273.15) * 100,
        steps=steps, converged=converged,
    )
    if progress:
        progress(1.0, "pronto")
    return r


def estudo_malha(p: Params, ns=(6, 8, 10, 12), progress=None):
    """Roda vários refinamentos e devolve uma lista de Result."""
    out = []
    for k, n in enumerate(ns):
        out.append(solve(replace(p, n=int(n))))
        if progress:
            progress((k + 1) / len(ns), f"malha n = {n} concluída")
    return out


def resumo(r: Result) -> str:
    p = r.p
    return (
        f"Vazões (Bernoulli):  V2 = {r.V2:.3f} m/s   Q = {r.Q*1e6:.1f} cm³/s\n"
        f"  ṁ quente = {r.m_hot:.4f} kg/s    ṁ frio = {r.m_cold:.4f} kg/s\n"
        f"  Re saída = {r.Re_out:,.0f}    Re efetivo = {r.Re_ef:.0f}\n"
        f"Malha: n = {p.n} células/D   passos = {r.steps}   convergiu: {'sim' if r.converged else 'NÃO'}\n"
        f"\nT saída (média ponderada)   = {r.T_out:.2f} °C\n"
        f"T saída (média aritmética)  = {r.T_out_arit:.2f} °C\n"
        f"T balanço de energia        = {r.T_balanco:.2f} °C\n"
        f"Desvio padrão na saída      = {r.sigma:.2f} K   índice de mistura = {r.MI:.3f}\n"
        f"\nExperimento = {p.T_exp:.1f} °C\n"
        f"Erro relativo (°C, como o artigo) = {r.err_C:.2f} %\n"
        f"Erro relativo (K)                 = {r.err_K:.2f} %\n"
        f"Artigo (CFX): 42 °C  ->  5,00 %"
    )


if __name__ == "__main__":
    import time
    t0 = time.time()
    res = solve(Params())
    print(resumo(res))
    print(f"\n[{time.time()-t0:.1f} s]")
