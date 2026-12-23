#!/usr/bin/env python3
"""
Exact single-trajectory 20-50 ns MM/GBSA (OBC2 / Amber igb=5, 0.15 M NaCl, ACE nonpolar SASA)
and per-residue contact occupancy (<0.4 nm) for all 10 official AlphaFold 3 BDCPP complexes.
Uses native GROMACS topologies (AMBER99SB-ILDN / CHARMM27 + GAFF2/AM1-BCC 4-Cl anionic BDCPP)
directly via OpenMM 8.5 on Apple Silicon OpenCL GPU.
"""
import os, sys, csv, json, time, tempfile
import numpy as np
import mdtraj as md
import openmm as mm
import openmm.app as app
import openmm.unit as unit
from openmm.app.internal.customgbforces import GBSAOBC2Force

BASE = "/Volumes/Lexar/BDCPP/r1_supplemental_analyses/af3_seeded_md"
INC_DIR = os.path.join(BASE, "_gmx_top")

TARGETS = [
    "PTGS2_mature", "ABL1_core", "ALOX5", "ESR1_LBD", "SIRT1_cat",
    "NFKBIA_ARD", "MIF", "S1PR3_AF3_POPC", "BCL2_dTM", "CASP9_cat"
]

# Standard AMBER mbondi2 radii (nm) & OBC2/HCT scale factors (matching gmx_MMPBSA igb=5)
RADII_MBONDI2 = {
    'H': 0.120, 'C': 0.170, 'N': 0.155, 'O': 0.150,
    'F': 0.147, 'P': 0.185, 'S': 0.180, 'CL': 0.175, 'BR': 0.185
}
SCALE_OBC2 = {
    'H': 0.85, 'C': 0.72, 'N': 0.79, 'O': 0.85,
    'F': 0.88, 'P': 0.86, 'S': 0.96, 'CL': 0.80, 'BR': 0.80
}

def detect_prot_mols(top_path):
    txt = open(top_path).read()
    mols_sec = txt.split("[ molecules ]")[-1]
    prot = []
    for line in mols_sec.splitlines():
        s = line.strip()
        if not s or s.startswith(";") or s.startswith("["):
            continue
        m = s.split()[0]
        if m.upper() not in ("UNL", "SOL", "NA", "CL", "POT", "CLA", "POPC", "TIP3", "HOH"):
            prot.append(m)
    return prot

def strip_top(top_path, keep_mols):
    lines = open(top_path).readlines()
    out, in_mols = [], False
    for line in lines:
        s = line.strip()
        if s.startswith("[") and "molecules" in s.lower():
            in_mols = True
            out.append(line)
            continue
        if in_mols:
            if s.startswith("["):
                in_mols = False
                out.append(line)
            elif not s or s.startswith(";"):
                out.append(line)
            elif s.split()[0] in keep_mols:
                out.append(line)
        else:
            out.append(line)
    return "".join(out)

def build_energy_contexts(top_path, inc_dir, plat_name="OpenCL", salt_molar=0.15):
    """
    Build 4 clean OpenMM contexts on the exact GROMACS topology for exact decomposition:
      1) vdW-only (NonbondedForce with all charges=0, LJ intact)
      2) ele-only (NonbondedForce with all LJ eps=0, charges intact)
      3) GB-polar (GBSAOBC2Force SA=None, igb=5, eps_in=1.0, eps_out=78.5, 0.15 M salt)
      4) GB+SA   (GBSAOBC2Force SA='ACE', igb=5, eps_in=1.0, eps_out=78.5, 0.15 M salt)
    Note: Internal bonded terms (bond/angle/dihedral/CMAP) cancel identically in single-trajectory MM/GBSA.
    """
    gt = app.GromacsTopFile(top_path, includeDir=inc_dir)
    sys_full = gt.createSystem(nonbondedMethod=app.NoCutoff)
    n_part = sys_full.getNumParticles()
    nb_orig = [f for f in sys_full.getForces() if isinstance(f, mm.NonbondedForce)][0]

    # Collect charges and atom properties
    bonded_to_N = set()
    for a1, a2 in gt.topology.bonds():
        e1 = (a1.element.symbol if a1.element else a1.name[0]).upper()
        e2 = (a2.element.symbol if a2.element else a2.name[0]).upper()
        if e1 == 'H' and e2 == 'N': bonded_to_N.add(a1.index)
        if e2 == 'H' and e1 == 'N': bonded_to_N.add(a2.index)

    # Helper to copy NonbondedForce with optional zeroing
    def make_nb_sys(zero_q=False, zero_lj=False):
        s = mm.System()
        for i in range(n_part):
            s.addParticle(sys_full.getParticleMass(i))
        nb = mm.NonbondedForce()
        nb.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
        for i in range(n_part):
            q, sig, eps = nb_orig.getParticleParameters(i)
            nb.addParticle(0.0 if zero_q else q, sig, 0.0 if zero_lj else eps)
        for k in range(nb_orig.getNumExceptions()):
            p1, p2, qp, sig, eps = nb_orig.getExceptionParameters(k)
            nb.addException(p1, p2, 0.0 if zero_q else qp, sig, 0.0 if zero_lj else eps)
        s.addForce(nb)
        return s

    def make_gb_sys(sa_mode):
        s = mm.System()
        for i in range(n_part):
            s.addParticle(sys_full.getParticleMass(i))
        kappa = 3.29 * np.sqrt(salt_molar) # 1.2742 nm^-1 at 0.15 M NaCl
        gb = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, SA=sa_mode, cutoff=None, kappa=kappa)
        for atom in gt.topology.atoms():
            q, sig, eps = nb_orig.getParticleParameters(atom.index)
            q_val = q.value_in_unit(unit.elementary_charge)
            el = (atom.element.symbol if atom.element else atom.name[0]).upper()
            if atom.name.upper().startswith("CL"):
                el = "CL"
            r = 0.130 if atom.index in bonded_to_N else RADII_MBONDI2.get(el, 0.170)
            sc = SCALE_OBC2.get(el, 0.80)
            # CustomAmberGBForceBase.addParticle handles -OFFSET and *scale automatically!
            gb.addParticle([q_val, r, sc])
        gb.finalize()
        s.addForce(gb)
        return s

    plat = mm.Platform.getPlatformByName(plat_name)
    s_vdw = make_nb_sys(zero_q=True, zero_lj=False)
    s_ele = make_nb_sys(zero_q=False, zero_lj=True)
    s_gb  = make_gb_sys(sa_mode=None)
    s_gbsa = make_gb_sys(sa_mode="ACE")

    # Combine all 4 forces into ONE single system with 4 distinct force groups for ultra-fast evaluation!
    s_all = mm.System()
    for i in range(n_part):
        s_all.addParticle(sys_full.getParticleMass(i))
    for grp, src_sys in enumerate([s_vdw, s_ele, s_gb, s_gbsa]):
        # Recreate force cleanly by XML roundtrip or direct build — even simpler: build directly into s_all!
        pass

    # Build 4 contexts? Actually 1 system with 4 force groups is 4x faster and 1/4 memory!
    def build_combined():
        s = mm.System()
        for i in range(n_part):
            s.addParticle(sys_full.getParticleMass(i))
        # Group 0: vdW
        nb_vdw = mm.NonbondedForce()
        nb_vdw.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
        # Group 1: ele
        nb_ele = mm.NonbondedForce()
        nb_ele.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
        for i in range(n_part):
            q, sig, eps = nb_orig.getParticleParameters(i)
            nb_vdw.addParticle(0.0, sig, eps)
            nb_ele.addParticle(q, sig, 0.0)
        for k in range(nb_orig.getNumExceptions()):
            p1, p2, qp, sig, eps = nb_orig.getExceptionParameters(k)
            nb_vdw.addException(p1, p2, 0.0, sig, eps)
            nb_ele.addException(p1, p2, qp, sig, 0.0)
        nb_vdw.setForceGroup(0)
        nb_ele.setForceGroup(1)
        s.addForce(nb_vdw)
        s.addForce(nb_ele)

        # Group 2: GB polar (OBC2 igb=5, SA=None)
        # Group 3: GB+ACE (OBC2 igb=5, SA='ACE')
        kappa = 3.29 * np.sqrt(salt_molar)
        gb_pol = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, SA=None, cutoff=None, kappa=kappa)
        gb_ace = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, SA="ACE", cutoff=None, kappa=kappa)
        for atom in gt.topology.atoms():
            q, sig, eps = nb_orig.getParticleParameters(atom.index)
            q_val = q.value_in_unit(unit.elementary_charge)
            el = (atom.element.symbol if atom.element else atom.name[0]).upper()
            if atom.name.upper().startswith("CL"):
                el = "CL"
            r = 0.130 if atom.index in bonded_to_N else RADII_MBONDI2.get(el, 0.170)
            sc = SCALE_OBC2.get(el, 0.80)
            gb_pol.addParticle([q_val, r, sc])
            gb_ace.addParticle([q_val, r, sc])
        gb_pol.finalize(); gb_pol.setForceGroup(2)
        gb_ace.finalize(); gb_ace.setForceGroup(3)
        s.addForce(gb_pol)
        s.addForce(gb_ace)
        ctx = mm.Context(s, mm.VerletIntegrator(0.001), plat)
        return ctx

    return build_combined(), n_part

def eval_4(ctx, xyz_nm):
    ctx.setPositions(xyz_nm)
    e_vdw  = ctx.getState(getEnergy=True, groups={0}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    e_ele  = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    e_gb   = ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    e_gbsa = ctx.getState(getEnergy=True, groups={3}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    e_sa   = e_gbsa - e_gb
    return e_vdw, e_ele, e_gb, e_sa

def compute_top_contacts(traj_sub, n_rec, top):
    """Per-residue contact occupancy (<0.4 nm any heavy atom) across 20-50 ns."""
    lig_heavy = np.array([i for i in range(n_rec, traj_sub.n_atoms) if top.atom(i).element.symbol != 'H'])
    res_atoms = {}
    for i in range(n_rec):
        a = top.atom(i)
        if a.element.symbol == 'H':
            continue
        key = f"{a.residue.name}{a.residue.resSeq}"
        res_atoms.setdefault(key, []).append(i)
    occ = {}
    xyz = traj_sub.xyz # (F, N, 3) nm
    lig_xyz = xyz[:, lig_heavy, :] # (F, L, 3)
    for rname, idxs in res_atoms.items():
        r_xyz = xyz[:, idxs, :] # (F, R, 3)
        # broadcast (F, R, L, 3)
        diff = r_xyz[:, :, None, :] - lig_xyz[:, None, :, :]
        dmin = np.sqrt(np.min(np.sum(diff * diff, axis=-1), axis=(1, 2)))
        frac = float(np.mean(dmin < 0.40))
        if frac >= 0.20:
            occ[rname] = (round(100.0 * frac, 1), round(float(dmin.mean()), 3))
    ranked = sorted(occ.items(), key=lambda x: (-x[1][0], x[1][1]))
    return ranked[:12]

def main():
    summary_rows = []
    contacts_all = {}
    t_all = time.time()
    print(f"{'Target':15s} | {'N':3s} | {'dE_vdW':12s} | {'dE_ele':12s} | {'dG_GB':12s} | {'dG_SA':10s} | {'dG_total (kcal/mol)':20s} | {'Time'}")
    print("-" * 112)

    for tgt in TARGETS:
        t0 = time.time()
        d = os.path.join(BASE, f"{tgt}_af3_md")
        top_src = os.path.join(d, "topol.top")
        prot_mols = detect_prot_mols(top_src)

        traj = md.load(os.path.join(d, "md_com_unwrapped_skip10.xtc"), top=os.path.join(d, "com_ref0.pdb"))
        sub = traj[traj.time >= 20000.0]
        n_f = len(sub)
        idx_rec = sub.topology.select("protein")
        n_rec = len(idx_rec)

        with tempfile.TemporaryDirectory() as tmp:
            for fn in os.listdir(d):
                if fn.endswith(".itp"):
                    os.symlink(os.path.join(d, fn), os.path.join(tmp, fn))
            com_p = os.path.join(tmp, "com.top")
            rec_p = os.path.join(tmp, "rec.top")
            lig_p = os.path.join(tmp, "lig.top")
            open(com_p, "w").write(strip_top(top_src, set(prot_mols + ["UNL"])))
            open(rec_p, "w").write(strip_top(top_src, set(prot_mols)))
            open(lig_p, "w").write(strip_top(top_src, {"UNL"}))

            c_com, nc = build_energy_contexts(com_p, INC_DIR, "OpenCL", 0.15)
            c_rec, nr = build_energy_contexts(rec_p, INC_DIR, "OpenCL", 0.15)
            c_lig, nl = build_energy_contexts(lig_p, INC_DIR, "OpenCL", 0.15)
            assert nc == sub.n_atoms and nr == n_rec and nl == sub.n_atoms - n_rec, (nc, nr, nl, sub.n_atoms)

            vdw_a, ele_a, gb_a, sa_a, tot_a = [], [], [], [], []
            for k in range(n_f):
                xyz = sub.xyz[k]
                vc, ec, gbc, sac = eval_4(c_com, xyz)
                vr, er, gbr, sar = eval_4(c_rec, xyz[:n_rec])
                vl, el, gbl, sal = eval_4(c_lig, xyz[n_rec:])
                dv = vc - vr - vl
                de = ec - er - el
                dg = gbc - gbr - gbl
                ds = sac - sar - sal
                vdw_a.append(dv); ele_a.append(de); gb_a.append(dg); sa_a.append(ds)
                tot_a.append(dv + de + dg + ds)

            vdw_a, ele_a, gb_a, sa_a, tot_a = map(np.array, [vdw_a, ele_a, gb_a, sa_a, tot_a])
            top_res = compute_top_contacts(sub, n_rec, sub.topology)
            contacts_all[tgt] = top_res

            # Save per-frame MM/GBSA CSV inside target directory
            pf_csv = os.path.join(d, "mmgbsa_obc2_20_50ns_frames.csv")
            with open(pf_csv, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["time_ns", "dE_vdW", "dE_ele", "dG_GB", "dG_SA", "dG_gas", "dG_solv", "dG_total"])
                for k in range(n_f):
                    w.writerow([round(float(sub.time[k])/1000.0, 3), round(vdw_a[k], 4), round(ele_a[k], 4),
                                round(gb_a[k], 4), round(sa_a[k], 4), round(vdw_a[k]+ele_a[k], 4),
                                round(gb_a[k]+sa_a[k], 4), round(tot_a[k], 4)])

            dt = time.time() - t0
            sem = float(tot_a.std(ddof=1) / np.sqrt(n_f))
            print(f"{tgt:15s} | {n_f:3d} | {vdw_a.mean():6.2f}±{vdw_a.std():4.2f} | {ele_a.mean():6.2f}±{ele_a.std():4.2f} | {gb_a.mean():6.2f}±{gb_a.std():4.2f} | {sa_a.mean():5.2f}±{sa_a.std():3.2f} | {tot_a.mean():7.2f} ± {tot_a.std():4.2f} (SEM {sem:.2f}) | {dt:4.1f}s")
            sys.stdout.flush()

            summary_rows.append({
                "Target": tgt,
                "N_frames_20_50ns": n_f,
                "dE_vdW_mean": round(float(vdw_a.mean()), 2), "dE_vdW_sd": round(float(vdw_a.std()), 2),
                "dE_ele_mean": round(float(ele_a.mean()), 2), "dE_ele_sd": round(float(ele_a.std()), 2),
                "dG_gas_mean": round(float((vdw_a + ele_a).mean()), 2), "dG_gas_sd": round(float((vdw_a + ele_a).std()), 2),
                "dG_GB_mean": round(float(gb_a.mean()), 2), "dG_GB_sd": round(float(gb_a.std()), 2),
                "dG_SA_mean": round(float(sa_a.mean()), 2), "dG_SA_sd": round(float(sa_a.std()), 2),
                "dG_solv_mean": round(float((gb_a + sa_a).mean()), 2), "dG_solv_sd": round(float((gb_a + sa_a).std()), 2),
                "dG_total_mean": round(float(tot_a.mean()), 2), "dG_total_sd": round(float(tot_a.std()), 2),
                "dG_total_sem": round(sem, 2),
                "Top_residues_20_50ns": "; ".join([f"{r}({p}%)" for r, (p, md_) in top_res[:6]])
            })

    out_csv = os.path.join(BASE, "mmgbsa_obc2_10targets_summary.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    out_json = os.path.join(BASE, "residue_contacts_10targets_20_50ns.json")
    with open(out_json, "w") as f:
        json.dump(contacts_all, f, indent=2)
    print(f"\nALL 10 TARGETS MM/GBSA + CONTACTS DONE IN {time.time()-t_all:.1f}s!")
    print("SAVED:", out_csv)
    print("SAVED:", out_json)

if __name__ == "__main__":
    main()
