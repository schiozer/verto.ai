"""Etapa 3 — MEF: placa MITC4, chapa QM6, convergência de malha, OpenSeesPy (placa e casca)."""
import math

import numpy as np
import pytest

from verto_struct.fem.analytical_plates import clamped_square_udl, navier_ss
from verto_struct.fem.convergence import mesh_study, richardson
from verto_struct.fem.membrane import MembraneModel, assert_membrane
from verto_struct.fem.mesh import rectangle
from verto_struct.fem.plate import PlateModel, assert_plate, wood_armer

E, NU, A, Q = 30e6, 0.3, 4.0, 10.0


def placa(n, h, bordas, a=A, b=A, q=Q):
    p = PlateModel(rectangle(a, b, n, n), E, NU, h)
    p.rectangular_edges(*bordas)
    if q:
        p.pressure(q)
    return p


# ------------------------------------------------------------------ placas
def test_apoiada_mindlin_vs_navier_convergencia():
    h = 0.10
    G = E / (2 * (1 + NU))
    D = E * h**3 / (12 * (1 - NU**2))
    ref = navier_ss(A, A, D, A / 2, A / 2, q=Q, shear_rigidity=5 / 6 * G * h)

    def run(n):
        r = placa(n, h, ["apoiada"] * 4).solve()
        assert_plate(r)
        return r.at(A / 2, A / 2)["deflection"]

    st = mesh_study(run, (8, 16, 32))
    assert st["aceito"] and st["monotonica"]
    assert 1.7 < st["p"] < 2.3                                  # MITC4: convergência O(h²)
    assert st["valores"][-1] == pytest.approx(ref["w"], rel=1e-3)
    assert st["extrapolado"] == pytest.approx(ref["w"], rel=2e-4)


def test_apoiada_momento_centro():
    h = 0.02
    D = E * h**3 / (12 * (1 - NU**2))
    r = placa(32, h, ["apoiada"] * 4).solve()
    ref = navier_ss(A, A, D, A / 2, A / 2, q=Q)
    c = r.at(A / 2, A / 2)
    assert c["mx"] == pytest.approx(ref["mx"], rel=2e-3)
    assert r.nodal()["my"][r.model.mesh.closest(A / 2, A / 2)] == pytest.approx(ref["my"], rel=2e-3)


def test_engastada_kirchhoff_flecha_e_momentos():
    h = 0.01                                                    # a/h = 400: placa fina (sem travamento)
    p = placa(32, h, ["engastada"] * 4)
    r = p.solve()
    assert_plate(r)
    ref = clamped_square_udl(Q, A, p.D)
    assert r.at(A / 2, A / 2)["deflection"] == pytest.approx(ref["w_centro"], rel=1e-3)
    assert r.at(A / 2, A / 2)["mx"] == pytest.approx(ref["m_centro"], rel=5e-3)
    X = p.mesh.nodes[:, 0]
    ed = r.edge_distribution(np.flatnonzero(np.isclose(X, 0)), (-1, 0))
    mid = list(ed["nodes"]).index(p.mesh.closest(0, A / 2))
    assert ed["m"][mid] == pytest.approx(ref["m_borda_meio"], rel=5e-3)


def test_sem_travamento_placa_muito_fina():
    h = A / 1e4
    p = placa(16, h, ["apoiada"] * 4)
    r = p.solve()
    ref = navier_ss(A, A, p.D, A / 2, A / 2, q=Q)
    assert r.at(A / 2, A / 2)["deflection"] == pytest.approx(ref["w"], rel=5e-3)


def test_carga_concentrada_centro():
    h = 0.02
    P = 50.0
    p = placa(32, h, ["apoiada"] * 4, q=0)
    p.point_load(A / 2, A / 2, P)
    r = p.solve()
    assert_plate(r)
    ref = navier_ss(A, A, p.D, A / 2, A / 2, P=P, x0=A / 2, y0=A / 2)
    assert r.at(A / 2, A / 2)["deflection"] == pytest.approx(ref["w"], rel=5e-3)


def test_malha_distorcida():
    h = 0.02
    m = rectangle(A, A, 16, 16)
    rng = np.random.default_rng(7)
    inner = m.where(lambda x, y: (x > 1e-6) & (x < A - 1e-6) & (y > 1e-6) & (y < A - 1e-6))
    m.nodes[inner] += rng.uniform(-0.2, 0.2, (len(inner), 2)) * (A / 16)
    p = PlateModel(m, E, NU, h)
    p.rectangular_edges(*["apoiada"] * 4)
    p.pressure(Q)
    r = p.solve()
    assert_plate(r)
    ref = navier_ss(A, A, p.D, A / 2, A / 2, q=Q)
    assert r.at(A / 2, A / 2)["deflection"] == pytest.approx(ref["w"], rel=1e-2)


def test_base_elastica_winkler_translacao_uniforme():
    k, h = 20000.0, 0.3
    p = placa(8, h, ["livre"] * 4)
    p.elastic_foundation(k)
    r = p.solve()
    assert_plate(r)
    np.testing.assert_allclose(r.deflection, Q / k, rtol=1e-9)
    assert abs(r.nodal()["mx"]).max() < 1e-6


def test_laje_lisa_em_pilares_equilibrio_e_simetria():
    h, a = 0.20, 6.0
    p = PlateModel(rectangle(a, a, 24, 24), E, NU, h)
    for x, y in ((0, 0), (a, 0), (a, a), (0, a)):
        p.column(x, y)
    p.pressure(8.0)
    r = p.solve()
    assert_plate(r)
    Rs = [r.R[3 * p.mesh.closest(x, y)] for x, y in ((0, 0), (a, 0), (a, a), (0, a))]
    np.testing.assert_allclose(Rs, 8.0 * a * a / 4, rtol=1e-9)


def test_reacoes_de_borda_somam_a_carga():
    """Reação distribuída da laje nas vigas de borda (carga nas vigas)."""
    p = placa(20, 0.12, ["apoiada", "apoiada", "engastada", "livre"], a=5.0, b=4.0)
    r = p.solve()
    assert_plate(r)
    X, Y = p.mesh.nodes.T
    tot = 0.0
    for sel, nrm in ((np.isclose(X, 0), (-1, 0)), (np.isclose(X, 5.0), (1, 0)), (np.isclose(Y, 0), (0, -1))):
        tot += r.edge_distribution(np.flatnonzero(sel), nrm)["R_total"]
    # nós de canto aparecem em duas bordas: descontar
    corners = [p.mesh.closest(0, 0), p.mesh.closest(5.0, 0)]
    tot -= sum(r.R[3 * c] for c in corners)
    assert tot == pytest.approx(Q * 5.0 * 4.0, rel=1e-9)


def test_wood_armer_casos_basicos():
    wa = wood_armer([10.0], [4.0], [0.0])
    assert wa["mx_inf"][0] == 10.0 and wa["my_inf"][0] == 4.0 and wa["mx_sup"][0] == 0.0
    wa = wood_armer([0.0], [0.0], [5.0])                  # torção pura: ±|mxy| nas duas faces
    assert wa["mx_inf"][0] == 5.0 and wa["my_inf"][0] == 5.0
    assert wa["mx_sup"][0] == -5.0 and wa["my_sup"][0] == -5.0
    wa = wood_armer([-2.0], [6.0], [3.0])                 # mx + |mxy| > 0 ... caso geral: resistência ≥ solicitação
    for th in np.linspace(0, math.pi, 37):
        c, s = math.cos(th), math.sin(th)
        mn = -2.0 * c * c + 6.0 * s * s + 2 * 3.0 * s * c
        assert wa["mx_inf"][0] * c * c + wa["my_inf"][0] * s * s >= mn - 1e-9


def test_concordancia_com_opensees_placa():
    pytest.importorskip("openseespy")
    from verto_struct.fem.shell_opensees import solve_shell

    a, b, n, h = 5.0, 4.0, 10, 0.15
    m = rectangle(a, b, n, n)
    p = PlateModel(m, E, NU, h)
    p.rectangular_edges("engastada", "apoiada", "apoiada", "livre")
    p.pressure(Q)
    r = p.solve()
    X, Y = m.nodes.T
    nodes3 = np.column_stack([X, Y, np.zeros_like(X)])
    fixed = {}
    for i in range(m.n_nodes):
        f = [True, True, False, False, False, True]          # membrana e "drilling" travados
        w, tx, ty = p.fixed[3 * i: 3 * i + 3]
        f[2] = bool(w)
        f[3] = bool(ty)                                       # rx = θy
        f[4] = bool(tx)                                       # ry = −θx
        fixed[i] = f
    o = solve_shell(nodes3, m.elems, E, NU, h, fixed, surface_load=(0, 0, -Q))
    c = m.closest(a / 2, b / 2)
    np.testing.assert_allclose(-o["d"][:, 2], r.deflection, rtol=1e-9, atol=1e-12)  # mesma formulação MITC4
    assert o["reaction_total"][2] == pytest.approx(Q * a * b, rel=1e-9)


# ------------------------------------------------------------------ chapa
def test_patch_test_chapa_distorcida():
    m = rectangle(1, 1, 3, 3)
    rng = np.random.default_rng(1)
    inner = m.where(lambda x, y: (x > 1e-9) & (x < 1 - 1e-9) & (y > 1e-9) & (y < 1 - 1e-9))
    m.nodes[inner] += rng.uniform(-0.1, 0.1, (len(inner), 2))
    mm = MembraneModel(m, 1000.0, 0.25, 0.1)
    f = lambda x, y: (1e-3 + 2e-3 * x + 1e-3 * y, -1e-3 + 0.5e-3 * x + 3e-3 * y)
    for n in m.where(lambda x, y: np.isclose(x, 0) | np.isclose(x, 1) | np.isclose(y, 0) | np.isclose(y, 1)):
        ux, uy = f(*m.nodes[n])
        mm.fix(n, dx=ux, dy=uy)
    r = mm.solve()
    assert_membrane(r)
    s_ex = mm.C @ np.array([2e-3, 3e-3, 1.5e-3])
    for n in inner:
        assert r.d[2 * n] == pytest.approx(f(*m.nodes[n])[0], abs=1e-14)
    for e in range(9):
        np.testing.assert_allclose(r.stress_at(e, 0.3, -0.7), s_ex, atol=1e-10)


def _flexao_pura(nx, ny, L=10.0, D=1.0, M=5.0, E_=1000.0):
    m = rectangle(L, D, nx, ny, 0, -D / 2)
    mm = MembraneModel(m, E_, 0.3, 1.0)
    mm.fix(m.where(lambda x, y: np.isclose(x, 0)), True, False)
    mm.fix(m.closest(0, 0), True, True)
    I = D**3 / 12
    ys = np.sort(m.nodes[m.where(lambda x, y: np.isclose(x, L)), 1])
    for y0, y1 in zip(ys[:-1], ys[1:]):
        s0, s1 = -M * y0 / I, -M * y1 / I
        hh = y1 - y0
        mm.nodal_load(m.closest(L, y0), Fx=hh * (2 * s0 + s1) / 6)
        mm.nodal_load(m.closest(L, y1), Fx=hh * (s0 + 2 * s1) / 6)
    return mm, m, M * L**2 / (2 * E_ * I)


def test_flexao_pura_exata_com_malha_grossa():
    mm, m, ref = _flexao_pura(4, 2)
    r = mm.solve()
    assert_membrane(r)
    assert r.d[2 * m.closest(10.0, 0) + 1] == pytest.approx(ref, rel=1e-9)
    assert r.nodal()["sx"][m.closest(5.0, 0.5)] == pytest.approx(-5.0 * 0.5 / (1 / 12), rel=1e-6)


def test_balanco_cortante_vs_timoshenko():
    L, D, P, E_, nu = 5.0, 1.0, 10.0, 1e5, 0.25
    I, Aa = D**3 / 12, D
    G = E_ / (2 * (1 + nu))
    ref = P * L**3 / (3 * E_ * I) + P * L / (5 / 6 * G * Aa)

    def run(n):
        m = rectangle(L, D, 5 * n, n, 0, -D / 2)
        mm = MembraneModel(m, E_, nu, 1.0)
        mm.fix(m.where(lambda x, y: np.isclose(x, 0)))
        ys = np.sort(m.nodes[m.where(lambda x, y: np.isclose(x, L)), 1])
        tau = lambda y: -1.5 * P / D * (1 - (2 * y / D) ** 2)        # cisalhamento parabólico
        g, w = np.polynomial.legendre.leggauss(4)
        for y0, y1 in zip(ys[:-1], ys[1:]):
            for gi, wi in zip(g, w):
                yy = (y1 - y0) / 2 * gi + (y0 + y1) / 2
                f = tau(yy) * wi * (y1 - y0) / 2
                t_ = (yy - y0) / (y1 - y0)
                mm.nodal_load(m.closest(L, y0), Fy=f * (1 - t_))
                mm.nodal_load(m.closest(L, y1), Fy=f * t_)
        r = mm.solve()
        assert_membrane(r)
        return -r.d[2 * m.closest(L, 0) + 1]

    st = mesh_study(run, (2, 4, 8))
    assert st["valores"][-1] == pytest.approx(ref, rel=0.02)


# ------------------------------------------------------------------ convergência e casca
def test_richardson_ordem_conhecida():
    f = lambda h: 1.0 + 0.3 * h**2
    r = richardson(f(0.4), f(0.2), f(0.1))
    assert r["p"] == pytest.approx(2.0, rel=1e-9)
    assert r["extrapolado"] == pytest.approx(1.0, rel=1e-12)


def test_scordelis_lo_opensees():
    """Cobertura cilíndrica de Scordelis-Lo (MacNeal & Harder, 1985): uz no meio da borda livre = −0,3024."""
    pytest.importorskip("openseespy")
    from verto_struct.fem.shell_opensees import cylinder_patch, solve_shell

    def run(n):
        nodes, quads, idx = cylinder_patch(25.0, 25.0, 40.0, n, n)
        fixed = {}

        def add(k, mask):
            fixed[k] = [a or b for a, b in zip(fixed.get(k, [False] * 6), mask)]
        for j in range(n + 1):
            add(idx[0, j], [False, True, True, False, False, False])   # diafragma rígido
            add(idx[n, j], [True, False, False, False, True, True])    # simetria em x = L/2
        for i in range(n + 1):
            add(idx[i, 0], [False, True, False, True, False, True])    # simetria na cumeeira
        r = solve_shell(nodes, quads, 4.32e8, 0.0, 0.25, fixed, surface_load=(0, 0, -90.0))
        assert r["reaction_total"][2] == pytest.approx(-r["load_total"][2], rel=1e-9)
        return -r["d"][idx[n, n], 2]

    st = mesh_study(run, (8, 16, 32))
    assert st["valores"][-1] == pytest.approx(0.3024, rel=0.01)
    assert st["extrapolado"] == pytest.approx(0.3024, rel=0.01)


def test_carga_linear_independe_da_malha():
    """Parede (carga linear) fora das linhas de nós: resultante exata e flecha convergente."""
    def run(n):
        p = placa(n, 0.12, ["apoiada"] * 4, q=0)
        p.line_load(7.0, (1.37, 0.0), (1.37, A))
        r = p.solve()
        assert_plate(r)
        assert r.R[0::3].sum() == pytest.approx(7.0 * A, rel=1e-9)
        return r.at(A / 2, A / 2)["deflection"]     # ponto fora da linha de carga (campo suave)

    st = mesh_study(run, (8, 16, 32))
    assert st["aceito"]
    h = 0.12
    D = E * h**3 / (12 * (1 - NU**2))
    G = E / (2 * (1 + NU))
    # referência: Navier com a linha discretizada em 400 cargas pontuais (série de deflexão converge)
    ys = (np.arange(400) + 0.5) * A / 400
    ref = sum(navier_ss(A, A, D, A / 2, A / 2, P=7.0 * A / 400, x0=1.37, y0=y, terms=60,
                        shear_rigidity=5 / 6 * G * h)["w"] for y in ys)
    assert st["valores"][-1] == pytest.approx(ref, rel=2e-3)
