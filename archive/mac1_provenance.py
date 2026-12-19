"""Provenance of deposited SARS-CoV-2 Mac1 models (Introduction, archive paragraph).

Per-residue profiles of modelled alternative conformations in chain A of every
deposited Mac1 crystal structure in space group P 4_3, and the share of their
variance explained by deposition provenance, against label permutations of the
same group sizes. The same profiles are rebuilt from PDB-REDO models.

Inputs: a folder of mmCIF files (deposited, from RCSB PDB) and a folder of
PDB-REDO final models (<id>_final.cif). Outputs: CSV tables in archive/results/.

Run:  python mac1_provenance.py <deposited_dir> <pdbredo_dir> <out_dir>
"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import gemmi
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.metrics import adjusted_rand_score, silhouette_score

MAC1_SEQ = ("SMVNSFSGYLKLTDNVYIKNADIVEEAKKVKPTVVVNAANVYLKHGGGVAGALNKATNNAMQVESDDYIATNGPL"
            "KVGGSCVLSGHNLAKHCLHVVGPNVNKGEDIQLLKSAYENFNQHEVLLAPLLSAGIFGADPIHSLRVCVDTVRTNVYLAVFDKNLYDKLVSSFL")
MIN_LEVEL = 10        # provenance levels with fewer entries are left out of that label's analysis
N_PERM = 200          # label permutations for the matched-size null
SEED = 20261219


# ---------------------------------------------------------------- parsing
def _first(block, tag):
    v = block.find_value(tag)
    return None if v in (None, "?", ".") else gemmi.cif.as_string(v)


def read_entry(path):
    """Header fields and per-residue chain-A descriptors of one mmCIF file."""
    doc = gemmi.cif.read(str(path))
    b = doc.sole_block()
    authors = list(b.find_loop("_audit_author.name"))
    rec = {
        "pdb_id": b.name.upper()[:4],
        "space_group": _first(b, "_symmetry.space_group_name_H-M") or _first(b, "_space_group.name_H-M_alt"),
        "deposit_date": _first(b, "_pdbx_database_status.recvd_initial_deposition_date"),
        "group_id": _first(b, "_pdbx_deposit_group.group_id"),
        "author_set": "; ".join(sorted(gemmi.cif.as_string(a) for a in authors)),
        "resolution": _first(b, "_refine.ls_d_res_high") or _first(b, "_reflns.d_resolution_high"),
        "r_free": _first(b, "_refine.ls_R_factor_R_free"),
    }
    st = gemmi.make_structure_from_block(b)
    st.setup_entities()
    alt, bf = {}, {}
    model = st[0]
    chain = next((c for c in model if c.name == "A"), None)
    if chain is not None:
        for res in chain:
            if res.het_flag == "H" or not gemmi.find_tabulated_residue(res.name) \
                    or not gemmi.find_tabulated_residue(res.name).is_amino_acid():
                continue
            n = res.seqid.num
            alt[n] = int(any(a.altloc != "\0" for a in res))
            bf[n] = float(np.mean([a.b_iso for a in res]))
    return rec, alt, bf


def build_tables(folder, pattern):
    recs, alts, bfs = [], {}, {}
    for p in sorted(Path(folder).glob(pattern)):
        try:
            rec, alt, bf = read_entry(p)
        except Exception as exc:  # unreadable file: recorded, not dropped silently
            print(f"skip {p.name}: {type(exc).__name__}")
            continue
        recs.append(rec)
        alts[rec["pdb_id"]] = alt
        bfs[rec["pdb_id"]] = bf
    meta = pd.DataFrame(recs).set_index("pdb_id")
    return meta, pd.DataFrame(alts).T.sort_index(axis=1), pd.DataFrame(bfs).T.sort_index(axis=1)


# ---------------------------------------------------------------- statistics
def r2_by_group(X, labels):
    """Share of total variance of the centred matrix explained by group means."""
    X = X - X.mean(0)
    tot = (X ** 2).sum()
    within = sum(((X[labels == g] - X[labels == g].mean(0)) ** 2).sum() for g in np.unique(labels))
    return 1 - within / tot


def r2_null(X, labels, rng, n=N_PERM):
    return np.array([r2_by_group(X, rng.permutation(labels)) for _ in range(n)])


def participation_ratio(X):
    lam = np.linalg.svd(X - X.mean(0), compute_uv=False) ** 2
    return lam.sum() ** 2 / (lam ** 2).sum()


def remove_group_means(X, labels):
    Y = X.astype(float).copy()
    for g in np.unique(labels):
        Y[labels == g] -= Y[labels == g].mean(0)
    return Y


def ward_clusters(X, k):
    return fcluster(linkage(X - X.mean(0), method="ward"), k, criterion="maxclust")


def provenance_table(A, meta, rng):
    rows = []
    month = meta["deposit_date"].str[:7]
    for name, lab in [("group deposition ID", meta["group_id"].fillna("none")),
                      ("deposition month", month),
                      ("author set", meta["author_set"])]:
        counts = lab.value_counts()
        keep = lab.isin(counts[counts >= MIN_LEVEL].index).values
        X, L = A[keep], lab.values[keep]
        r2 = r2_by_group(X, L)
        null = r2_null(X, L, rng)
        rows.append(dict(label=name, levels=len(np.unique(L)), n=int(keep.sum()), r2=r2,
                         null_mean=null.mean(), null_q95=np.quantile(null, 0.95),
                         p=(1 + (null >= r2).sum()) / (1 + len(null)),
                         pr_raw=participation_ratio(X), pr_removed=participation_ratio(remove_group_means(X, L))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- driver
def select_entries(meta, A):
    p43 = meta["space_group"].str.replace(" ", "").str.upper() == "P43"
    ids = meta.index[p43]
    return ids


def main(dep_dir, redo_dir, out_dir):
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    meta, A_all, B_all = build_tables(dep_dir, "*.cif")
    ids = select_entries(meta, A_all)
    # residues observed in chain A of at least 90% of the P4_3 entries
    obs = A_all.loc[ids].notna().mean(0)
    cols = obs.index[obs >= 0.9]
    A = A_all.loc[ids, cols].fillna(0).values.astype(float)
    Bp = B_all.loc[ids, cols]
    Bp = (Bp.div(Bp.mean(1), axis=0)).fillna(1.0).values  # B relative to the entry's mean
    meta = meta.loc[ids]
    meta.to_csv(out / "entries.csv")
    print(f"entries {len(meta)}, residues {len(cols)} ({cols.min()}-{cols.max()})")

    # provenance
    prov = provenance_table(A, meta, rng)
    prov.insert(0, "models", "deposited")

    # protocol clusters from the profiles alone
    sil = []
    for k in range(2, 11):
        lab = ward_clusters(A, k)
        s = silhouette_score(A, lab)
        sh = []
        for _ in range(25):
            S = np.column_stack([rng.permutation(c) for c in A.T])
            sh.append(silhouette_score(S, ward_clusters(S, k)))
        sil.append(dict(k=k, silhouette=s, null_mean=np.mean(sh)))
    sil = pd.DataFrame(sil)
    lab2 = ward_clusters(A, 2)
    sizes = Counter(lab2)
    clus = pd.DataFrame([dict(cluster=c, n=sizes[c], mean_altloc_residues=A[lab2 == c].sum(1).mean())
                         for c in sorted(sizes)])
    keep = meta["author_set"].isin(meta["author_set"].value_counts()[lambda s: s >= MIN_LEVEL].index).values
    extra = dict(
        n_entries=len(meta), n_residues=len(cols),
        ari_clusters_author_set=adjusted_rand_score(meta["author_set"].values[keep], lab2[keep]),
        r2_altloc_by_clusters=r2_by_group(A, lab2),
        r2_bfactor_by_clusters=r2_by_group(Bp, lab2),
        pr_altloc=participation_ratio(A),
        pr_altloc_clusters_removed=participation_ratio(remove_group_means(A, lab2)),
        pr_bfactor=participation_ratio(Bp),
    )

    # PDB-REDO
    rmeta, RA_all, _ = build_tables(redo_dir, "*_final.cif")
    common = [i for i in ids if i in RA_all.index]
    RA = RA_all.reindex(index=common, columns=cols).fillna(0).values.astype(float)
    rm = meta.loc[common]
    rprov = provenance_table(RA, rm, rng)
    rprov.insert(0, "models", "PDB-REDO")
    dprov_common = provenance_table(A[np.isin(ids, common)], rm, rng)
    dprov_common.insert(0, "models", "deposited, PDB-REDO subset")
    lab_c = lab2[np.isin(ids, common)]
    redo_clus = pd.DataFrame([dict(cluster=c, n=int((lab_c == c).sum()),
                                   deposited_mean=A[np.isin(ids, common)][lab_c == c].sum(1).mean(),
                                   pdbredo_mean=RA[lab_c == c].sum(1).mean()) for c in sorted(set(lab_c))])
    extra.update(n_pdbredo=len(common), pr_altloc_pdbredo=participation_ratio(RA))

    pd.concat([prov, dprov_common, rprov]).to_csv(out / "provenance_r2.csv", index=False)
    sil.to_csv(out / "silhouette.csv", index=False)
    clus.to_csv(out / "clusters.csv", index=False)
    redo_clus.to_csv(out / "clusters_pdbredo.csv", index=False)
    pd.Series(extra).to_csv(out / "summary.csv", header=["value"])
    return prov, dprov_common, rprov, sil, clus, redo_clus, extra


if __name__ == "__main__":
    main(*sys.argv[1:4])
