"""Confere o py_bundle.json isolado (como no navegador): extrai os arquivos e roda cada aba com dados padrão."""
import json, pathlib, subprocess, sys, tempfile

site = pathlib.Path(__file__).parent.parent / "site"
bundle = json.loads((site / "py_bundle.json").read_text(encoding="utf-8"))
tmp = pathlib.Path(tempfile.mkdtemp())
for k, v in bundle.items():
    p = tmp / k
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(v, encoding="utf-8")
perfil = "\n".join(["6 silte arenoso", "8 silte arenoso"] + [f"{n} areia siltosa" for n in range(10, 30, 2)])
casos = {
    "pilar": dict(b=.2, h=.5, lex=2.9, ley=2.9, Nd=1100, Mx_topo=40, Mx_base=-20, My_topo=0, My_base=0, fck=30, cobrimento=.03, nx=2, ny=4, metodo="curvatura", pe=2.9, n_pav=1, h_viga=.5),
    "lajelisa": dict(vx=[7.5, 7.5, 7.5], vy=[7, 7], h=.22, c1=.3, c2=.5, fck=35, g_rev=1.5, q=2, cordoalha="12,7", perdas=15, k_bal=80, uso="residencial"),
    "ligacao": dict(Vd=150, nb=3, db=19, classe="A325", tch=8, hch=230, tw=6.3, aco_ch="A36", aco_viga="A572 Gr50", s_b=75, ev=40, eh=40, perna=6, eletrodo="E70", rosca="sim"),
    "placabase": dict(Nd=800, Md=60, Vd=40, dp=300, bfp=200, Np=450, Bp=350, fck=25, aco_placa="A36", nch=2, dch=25, chumbador="ASTM F1554 Gr36", fch=0, A2A1=1),
    "adensamento": dict(B=3, L=3, q=150, Df=1.5, NA=2, camadas="2 18 areia\n6 16 argila 1,2 0,6 0,08 1 2\n5 20 areia", drenagem="dupla", lim=0),
    "radier": dict(Lx=11.2, Ly=11.2, h=.6, k=20000, sigma_adm=150, fck=30, cobrimento=.04, pilares_txt="0.6 0.6 30 30 600 200\n5.6 5.6 30 30 600 200\n10.6 10.6 30 30 600 200\n0.6 10.6 30 30 600 200\n10.6 0.6 30 30 600 200"),
    "terca": dict(bw_mm=150, bf_mm=60, D_mm=20, t_mm=2, aco="ZAR345", vao=5, espac=1.8, incl=10, g=.1, q=.25, w=.6, tirantes=1),
    "tesoura": dict(vao=12, h_apoio=.5, incl=15, paineis=4, espac=5, g=.15, q=.25, w=.7, bz_bw=100, bz_bf=50, bz_D=17, bz_t=2.65, dg_bw=75, dg_bf=40, dg_D=15, dg_t=2, aco="CF26", Lt_inf=0),
    "viga": dict(vaos=[5, 6], bw=.2, h=.5, fck=25, g=15, q=5, cobrimento=.03, extremos="apoiado", uso="residencial", caa=2),
    "sapata": dict(Nk=1200, Mxk=0, Myk=80, ap=.25, bp=.6, sigma_adm=300, fck=25, cobrimento=.05, esperas="8 φ16"),
    "bloco": dict(Nd=2100, n=3, Mxd=0, Myd=0, ap=.4, phi_e=.4, e=0, fck=30, Qadm=600),
    "estaca": dict(perfil=perfil, tipo="helice", D=.4, L=8, FS=2),
    "divisa": dict(N1=800, N2=1200, l=4.5, p1x=.2, p1y=.4, p2x=.3, p2y=.3, sigma_adm=250, fck=25, folga=.025, razao=2, vb=.4, vh=1.2),
    "associada": dict(N1=900, N2=900, l=3, p1x=.3, p1y=.3, p2x=.3, p2y=.3, sigma_adm=300, fck=25, vb=.5, vh=1),
    "recalque": dict(perfil=perfil, B=2, L=2.5, q=250, Df=1.5, gamma=18, t=10, lim=25),
    "vento": dict(V0=40, S1=1, categoria=4, grupo=2, largura=15, profundidade=12, n_pav=10, pe_direito=3, Ca=1.25, n_porticos=3, vaos=[5, 5, 5], pb=.25, ph=.5, vb=.2, vh=.5, fck=30, gk=30, qk=8, uso="residencial"),
    "escada": dict(espelho=.175, piso=.28, n_espelhos=14, h=.15, patamar_ini=0, patamar_fim=0, revestimento=1, q=2.5, fck=25, cobrimento=.025, uso="residencial"),
    "reservatorio": dict(a=3, b=2.5, H=2, H_agua=1.8, hp=.15, hf=.15, ht=.1, fck=30, tampa="sim", q_tampa=1, wk_lim=.2, cobrimento=.03),
    "muro": dict(H=3, hs=.35, t_topo=.2, t_base=.3, ponta=.6, talao=1.8, gamma_s=18, phi_s=30, q=10, sigma_adm=200, delta=0, h_frente=1, fck=25, cobrimento=.04),
    "consolo": dict(tipo="consolo", Fd=500, Hd="", a=.3, b=.4, h=.6, d=.55, c_apoio=.15, larg_pilar=.4, fck=30),
    "vigaparede": dict(l=5, h=4, b=.2, c_apoio=.3, p=200, p_inf=0, fck=30, n_vaos=1),
    "vigaparede_c": dict(l=5, h=3, b=.2, c_apoio=.4, p=200, p_inf=0, fck=30, n_vaos=2),
    "consolo_mc": dict(tipo="consolo", Fd=500, Hd="", a=.12, b=.4, h=.6, d=.55, c_apoio=.15, larg_pilar=.4, fck=30),
    "nervurada": dict(tipo="bi", lx=7, ly=6, s_eixo=.6, bw=.12, h=.3, hf=.05, b0="apoiada", b1="apoiada", b2="apoiada", b3="apoiada", g_rev=1.5, q=2, enchimento=0, fck=30, cobrimento=.025, uso="residencial"),
    "protendida": dict(vaos=[8, 8, 8], h=.2, fck=35, g_rev=1.5, q=2, cordoalha="12,7", perdas=15, k_bal=80, uso="residencial"),
    "galpao": dict(L=20, H=6, incl=10, espac=6, comprimento=40, base="rotulada", aco="A572", tipo="soldado", cd=550, cbf=250, ctf=12.5, ctw=8, vd=500, vbf=200, vtf=12.5, vtw=6.3, g_cob=.2, q_cob=.25, g_fech=.1, V0=40, S1=1, categoria=3, grupo=3, c1=.7, c2=-.5, c3=-.9, c4=-.5, c5=-.8, c6=-.8, Ly_col=0, Lb_viga=2.5),
    "edificio": dict(pilares_tab="1.1 20x120; 2.2 sem", sem_laje="3.2", sem_viga="", dim="sim", cob_v=.03, cob_p=.03, vx=[5, 5, 5], vy=[4.5, 4.5], n_pav=8, pe_direito=3, pbx=.25, pby=.6, vb=.2, vh=.55, tl=.12, g_rev=1.5, q=2, parede=6, fck=30, V0=40, Ca_x=1.2, Ca_y=1.2, categoria=4, grupo=2, uso="residencial"),
}
code = f"""
import sys, json; sys.path.insert(0, {str(tmp / 'py')!r})
import verto_app as v
casos = json.loads({json.dumps(json.dumps(casos))})
falhas = []
for nome, d in casos.items():
    r = json.loads(v.run(nome.split("_")[0], json.dumps(d)))
    if "erro" in r: falhas.append((nome, r["erro"]))
    print(nome, "erro: " + r["erro"] if "erro" in r else "ok")
sys.exit(1 if falhas else 0)
"""
sys.exit(subprocess.run([sys.executable, "-I", "-c", code], cwd=tmp).returncode)
