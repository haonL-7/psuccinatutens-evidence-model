#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
model3 -- conditional (sequential) expected information gain.

The model owns exactly one new quantity:

    I(C ; Y_D2 | Y_D1) = E_{Y_D1}[ I(C ; Y_D2 | Y_D1 = y) ]
    I(C ; Y_D1 | Y_D2)                       (the mirror order)

Everything else is model2, unchanged and untouched: the 23 edges, their priors,
the detection channels, the transfer coefficients, the six designs, the four
claim expressions and the four claim weights are read from model2's two TSV
files through model2/model.py, which this file imports read-only.  No number is
written into model2 and no parameter is written into this file: the pair, the
shared-edge policy, the two independence reference readings, the Monte Carlo
draw count and its tolerance are rows of assumptions_addendum.tsv, and every
numeric parameter still comes from model2/edges.tsv or model2/assumptions.tsv.

The one modelling question this file answers correctly is the dependence that
D1 and D2 share.  Both designs name E18, so Y_D1 and Y_D2 are dependent:

    P(y1, y2) = sum_b P(b) P(y1|b) P(y2|b)     b = state of the shared edges
    posterior = every edge given (y1, y2)      the shared edge takes BOTH
                                              likelihoods, once each

Dropping b, i.e. writing P(y1)P(y2), is the independence assumption whose
effect the comparison block measures.  Conditioning on C instead of on b would
be a second, subtler error: C is an AND over edges, so given C even the designs'
private measurements are dependent.

No information quantity here is truncated: there is no max(., 0) anywhere, and
a negative value is reported as a failed consistency check rather than floored.
"""

from __future__ import annotations

import hashlib
import itertools
import os
import sys
from pathlib import Path

import numpy as np

# importing model2's core must leave no trace in model2/: no .pyc, no results
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
# Default to the sibling model/ directory shipped in the same data package;
# MODEL2_DIR overrides it for an out-of-package copy.
MODEL2 = Path(os.environ.get("MODEL2_DIR") or (HERE.parent / "model")).resolve()
if not (MODEL2 / "model.py").exists():
    sys.exit("model core not found at %s; set MODEL2_DIR to the directory containing model.py" % MODEL2)
if str(MODEL2) not in sys.path:
    sys.path.insert(0, str(MODEL2))
import model as core  # noqa: E402  (import only; model2 writes nothing unless __main__)

RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)
ADDENDUM = HERE / "assumptions_addendum.tsv"
M2_EIG = MODEL2 / "results" / "eig_by_claim_share.tsv"


# ---------------------------------------------------------------------------
# 0. helpers
# ---------------------------------------------------------------------------

def sha256(path: Path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def declared(reg, prefix):
    out = {}
    key = prefix + "["
    for k in reg.order:
        if k.startswith(key) and k.endswith("]"):
            out[k[len(key):-1]] = reg.text(k)
    return out


def split_pair(s):
    a, b = [x.strip() for x in s.split(";")]
    return a, b


# ---------------------------------------------------------------------------
# 1. the joint outcome distribution of two designs
# ---------------------------------------------------------------------------

def tables(M, d1, d2, post):
    """The joint, its two margins, and the three posterior matrices
    (after the first design, after the second, after both)."""
    ids1, idx1, ce1, fe1, combos1 = core.design_branches(M, d1)
    ids2, idx2, ce2, fe2, combos2 = core.design_branches(M, d2)
    p1, p2 = post[idx1], post[idx2]
    Ppos1 = p1 * ce1 + (1.0 - p1) * fe1
    Pneg1 = p1 * (1.0 - ce1) + (1.0 - p1) * (1.0 - fe1)
    Ppos2 = p2 * ce2 + (1.0 - p2) * fe2
    Pneg2 = p2 * (1.0 - ce2) + (1.0 - p2) * (1.0 - fe2)
    n1, n2 = combos1.shape[0], combos2.shape[0]

    P1 = np.prod(np.where(combos1 > 0, Ppos1, Pneg1), axis=1)
    P2 = np.prod(np.where(combos2 > 0, Ppos2, Pneg2), axis=1)

    s1, s2 = set(ids1), set(ids2)
    shared = [e for e in ids1 if e in s2]
    priv1 = [j for j, e in enumerate(ids1) if e not in s2]
    priv2 = [j for j, e in enumerate(ids2) if e not in s1]
    fac1 = (np.prod(np.where(combos1[:, priv1] > 0, Ppos1[priv1], Pneg1[priv1]), axis=1)
            if priv1 else np.ones(n1))
    fac2 = (np.prod(np.where(combos2[:, priv2] > 0, Ppos2[priv2], Pneg2[priv2]), axis=1)
            if priv2 else np.ones(n2))

    link = [(ids1.index(e), ids2.index(e), M["eidx"][e], float(post[M["eidx"][e]])) for e in shared]
    Pj = np.zeros((n1, n2))
    for st in itertools.product([1.0, 0.0], repeat=len(link)):
        Q, L1, L2 = 1.0, np.ones(n1), np.ones(n2)
        for (j1, j2, _ei, pe), b in zip(link, st):
            Q *= pe if b > 0.5 else (1.0 - pe)
            hi1 = b * ce1[j1] + (1.0 - b) * fe1[j1]
            lo1 = b * (1.0 - ce1[j1]) + (1.0 - b) * (1.0 - fe1[j1])
            L1 = L1 * np.where(combos1[:, j1] > 0, hi1, lo1)
            hi2 = b * ce2[j2] + (1.0 - b) * fe2[j2]
            lo2 = b * (1.0 - ce2[j2]) + (1.0 - b) * (1.0 - fe2[j2])
            L2 = L2 * np.where(combos2[:, j2] > 0, hi2, lo2)
        Pj += Q * np.outer(L1 * fac1, L2 * fac2)

    lo = core.logit(post)
    lr1 = np.log(np.where(combos1 > 0, ce1 / fe1, (1.0 - ce1) / (1.0 - fe1)))
    lr2 = np.log(np.where(combos2 > 0, ce2 / fe2, (1.0 - ce2) / (1.0 - fe2)))
    inc1 = np.zeros((n1, M["ne"]))
    for j, e in enumerate(ids1):
        inc1[:, M["eidx"][e]] += lr1[:, j]
    inc2 = np.zeros((n2, M["ne"]))
    for j, e in enumerate(ids2):
        inc2[:, M["eidx"][e]] += lr2[:, j]

    return dict(ids1=ids1, ids2=ids2, combos1=combos1, combos2=combos2,
                ce1=ce1, fe1=fe1, ce2=ce2, fe2=fe2, Ppos1=Ppos1, Ppos2=Ppos2,
                P1=P1, P2=P2, Pj=Pj,
                postmat1=core.sig(lo[None, :] + inc1),
                postmat2=core.sig(lo[None, :] + inc2),
                postmat=core.sig(lo[None, None, :] + inc1[:, None, :] + inc2[None, :, :]),
                shared=shared, shared_idx=[l[2] for l in link],
                n1=n1, n2=n2)


# ---------------------------------------------------------------------------
# 2. the quantity
# ---------------------------------------------------------------------------

def claim_terms(M, tb, node, post):
    eidx = M["eidx"]
    Pj, P1, P2 = tb["Pj"], tb["P1"], tb["P2"]
    V = np.asarray(core.eval_expr(node, tb["postmat"], eidx), float)
    V1 = np.asarray(core.eval_expr(node, tb["postmat1"], eidx), float)
    V2 = np.asarray(core.eval_expr(node, tb["postmat2"], eidx), float)
    v0 = float(core.eval_expr(node, post, eidx))
    H0 = float(core.entropy(v0))

    w1 = np.where(P1[:, None] > 0, Pj / np.where(P1[:, None] > 0, P1[:, None], 1.0), 0.0)
    w2 = np.where(P2[None, :] > 0, Pj / np.where(P2[None, :] > 0, P2[None, :], 1.0), 0.0)
    V1mix = np.sum(w1 * V, axis=1)
    V2mix = np.sum(w2 * V, axis=0)

    I1 = H0 - float(np.sum(P1 * core.entropy(V1)))
    I2 = H0 - float(np.sum(P2 * core.entropy(V2)))
    Ij = H0 - float(np.sum(Pj * core.entropy(V)))
    C21, C12 = Ij - I1, Ij - I2
    z = abs(I2) > core.TOL_MART
    return dict(
        v0=v0, H0=H0, V=V, V1=V1, V2=V2, V1mix=V1mix, V2mix=V2mix,
        I1=I1, I2=I2, Ij=Ij, C21=C21, C12=C12,
        overlap=I2 - C21,
        overlap_frac=(I2 - C21) / I2 if z else None,
        cond_over_marginal=C21 / I2 if z else None,
        e_norm=abs(float(Pj.sum()) - 1.0),
        e_marg1=float(np.max(np.abs(Pj.sum(axis=1) - P1))),
        e_marg2=float(np.max(np.abs(Pj.sum(axis=0) - P2))),
        e_mart=abs(float(np.sum(Pj * V)) - v0),
        e_mix1=float(np.max(np.abs(V1mix - V1))),
        e_mix2=float(np.max(np.abs(V2mix - V2))),
        e_chain1=abs(Ij - I1 - C21),
        e_chain2=abs(Ij - I2 - C12),
        e_kl1=abs(I1 - float(np.sum(P1 * core.kl_bits(V1, v0)))),
        e_kl2=abs(I2 - float(np.sum(P2 * core.kl_bits(V2, v0)))),
        e_klj=abs(Ij - float(np.sum(Pj * core.kl_bits(V, v0)))),
        e_klc21=abs(C21 - float(np.sum(Pj * core.kl_bits(V, V1[:, None])))),
        e_klc12=abs(C12 - float(np.sum(Pj * core.kl_bits(V, V2[None, :])))),
        e_sym=abs((I1 + C21) - (I2 + C12)),
        tv=0.5 * float(np.abs(Pj - np.outer(P1, P2)).sum()),
        prod_dev=float(np.max(np.abs(Pj - np.outer(P1, P2)))),
        neg=float(min(I1, I2, Ij, C21, C12)),
    )


def indep_terms(M, tb, node, post):
    """The same arithmetic under the assertion that the two experiments are
    independent: joint = product of the margins, and the shared edge takes the
    two likelihoods as if they were independent evidence on it."""
    eidx = M["eidx"]
    P1, P2 = tb["P1"], tb["P2"]
    Pind = np.outer(P1, P2)
    V = np.asarray(core.eval_expr(node, tb["postmat"], eidx), float)
    v0 = float(core.eval_expr(node, post, eidx))
    H0 = float(core.entropy(v0))
    V1i = np.sum(P2[None, :] * V, axis=1)
    V2i = np.sum(P1[:, None] * V, axis=0)
    Ij = H0 - float(np.sum(Pind * core.entropy(V)))
    I1 = H0 - float(np.sum(P1 * core.entropy(V1i)))
    I2 = H0 - float(np.sum(P2 * core.entropy(V2i)))
    return dict(Ij=Ij, I1=I1, I2=I2, C21=Ij - I1, C12=Ij - I2,
                e_mart=abs(float(np.sum(Pind * V)) - v0))


def mc_joint(M, tb, node, post, n_mc, seed):
    """Sample the generative process and re-estimate the joint and the three
    information quantities without using the way Pj is constructed."""
    rng = np.random.default_rng(seed)
    eidx = M["eidx"]
    ids1, ids2 = tb["ids1"], tb["ids2"]
    k1, k2 = len(ids1), len(ids2)
    st = {e: rng.random(n_mc) < float(post[eidx[e]]) for e in tb["shared"]}

    def draw(ids, ce, fe, Ppos, k):
        code = np.zeros(n_mc, dtype=np.int64)
        for j, e in enumerate(ids):
            if e in st:
                y = rng.random(n_mc) < np.where(st[e], ce[j], fe[j])
            else:
                y = rng.random(n_mc) < Ppos[j]
            # combos come from itertools.product([1,0]) so the all-ones branch is row 0
            code += ((1 - y.astype(np.int64)) << (k - 1 - j))
        return code

    c1 = draw(ids1, tb["ce1"], tb["fe1"], tb["Ppos1"], k1)
    c2 = draw(ids2, tb["ce2"], tb["fe2"], tb["Ppos2"], k2)
    flat = np.bincount(c1 * tb["n2"] + c2, minlength=tb["n1"] * tb["n2"]).reshape(tb["n1"], tb["n2"])
    Phat = flat / float(n_mc)
    V = np.asarray(core.eval_expr(node, tb["postmat"], eidx), float)
    V1 = np.asarray(core.eval_expr(node, tb["postmat1"], eidx), float)
    V2 = np.asarray(core.eval_expr(node, tb["postmat2"], eidx), float)
    v0 = float(core.eval_expr(node, post, eidx))
    H0 = float(core.entropy(v0))
    return dict(
        Phat=Phat, e_p=float(np.max(np.abs(Phat - tb["Pj"]))),
        I1=H0 - float(np.mean(core.entropy(V1[c1]))),
        I2=H0 - float(np.mean(core.entropy(V2[c2]))),
        Ij=H0 - float(np.mean(core.entropy(V[c1, c2]))),
        C21=float(np.mean(core.kl_bits(V[c1, c2], V1[c1]))),
        e_mart=abs(float(np.mean(V[c1, c2])) - v0),
    )


# ---------------------------------------------------------------------------
# 3. main
# ---------------------------------------------------------------------------

def main():
    reg = core.Register(ADDENDUM)
    M = core.load_model()
    dmap = {d["id"]: d for d in M["designs"]}
    recs = core.build_observations(M)
    post, _bf = core.posteriors(M["priors"], recs, M["ne"])
    claims = M["claims"]
    cids = ["C1", "C2a", "C2b", "C3"]
    n_mc = int(reg.num("n_mc_conditional"))
    mc_tol = reg.num("mc_tolerance")
    seed = int(M["reg"].num("seed"))

    pairs = [(k, split_pair(v), "reported_pair") for k, v in declared(reg, "pair").items()]
    pairs += [(k, split_pair(v), "structure_check_pair") for k, v in declared(reg, "pair_check").items()]

    m2 = {(r["design_id"], r["claim"]): float(r["EIG_bits"]) for r in core.rtsv(M2_EIG)}

    chk, OUT, L = [], [], []

    def chk_le(name, value, tol):
        chk.append([name, float(value), float(tol), "le", "PASS" if value <= tol else "FAIL"])

    def chk_ge(name, value, tol):
        chk.append([name, float(value), float(tol), "ge", "PASS" if value >= -tol else "FAIL"])

    def add(pid, role, claim, metric, value, unit, weighted, validity, source):
        OUT.append([pid, role, claim, d1id, d2id, "+".join(sorted(tb["shared"])) if tb["shared"] else "none",
                    metric, value, unit, weighted, validity, source])

    rep = None
    for pid, (a, b), role in pairs:
        d1, d2 = dmap[a], dmap[b]
        d1id, d2id = d1["id"], d2["id"]
        tb = tables(M, d1, d2, post)
        terms, inds = {}, {}
        for cid in cids:
            node = claims[cid]["node"]
            t = claim_terms(M, tb, node, post)
            terms[cid] = t
            tag = "%s %s" % (pid, cid)
            chk_le(tag + "|joint normalisation", t["e_norm"], core.TOL_NORM)
            chk_le(tag + "|joint marginal = first-design marginal", t["e_marg1"], core.TOL_MART)
            chk_le(tag + "|joint marginal = second-design marginal", t["e_marg2"], core.TOL_MART)
            chk_le(tag + "|martingale E[P(C|y1,y2)] = P(C)", t["e_mart"], core.TOL_MART)
            chk_le(tag + "|first-order claim prob: joint route = own posterior", t["e_mix1"], core.TOL_MART)
            chk_le(tag + "|second-order claim prob: joint route = own posterior", t["e_mix2"], core.TOL_MART)
            chk_le(tag + "|chain I(C;Y1)+I(C;Y2|Y1) = I(C;Y1,Y2)", t["e_chain1"], core.TOL_KL)
            chk_le(tag + "|chain I(C;Y2)+I(C;Y1|Y2) = I(C;Y1,Y2)", t["e_chain2"], core.TOL_KL)
            chk_le(tag + "|entropy difference = expected KL, first", t["e_kl1"], core.TOL_KL)
            chk_le(tag + "|entropy difference = expected KL, second", t["e_kl2"], core.TOL_KL)
            chk_le(tag + "|entropy difference = expected KL, joint", t["e_klj"], core.TOL_KL)
            chk_le(tag + "|entropy difference = expected KL, conditional second|first", t["e_klc21"], core.TOL_KL)
            chk_le(tag + "|entropy difference = expected KL, conditional first|second", t["e_klc12"], core.TOL_KL)
            chk_le(tag + "|symmetric pair identity (I1+C21) = (I2+C12)", t["e_sym"], core.TOL_KL)
            chk_ge(tag + "|no quantity negative and nothing truncated", t["neg"], core.TOL_MART)
            if role == "reported_pair":
                mc = mc_joint(M, tb, node, post, n_mc, seed)
                chk_le(tag + "|MC: joint cell probabilities agree", mc["e_p"], mc_tol)
                chk_le(tag + "|MC: martingale E[P(C|y1,y2)] = P(C)", mc["e_mart"], mc_tol)
                chk_le(tag + "|MC: I(C;Y1) agrees", abs(mc["I1"] - t["I1"]), mc_tol)
                chk_le(tag + "|MC: I(C;Y2) agrees", abs(mc["I2"] - t["I2"]), mc_tol)
                chk_le(tag + "|MC: I(C;Y1,Y2) agrees", abs(mc["Ij"] - t["Ij"]), mc_tol)
                chk_le(tag + "|MC: I(C;Y2|Y1) agrees", abs(mc["C21"] - t["C21"]), mc_tol)
                terms[cid]["mc"] = mc
            inds[cid] = indep_terms(M, tb, node, post)
            if role == "reported_pair":
                add(pid, role, cid, "forced_independence[doublecount]_martingale_residual",
                    inds[cid]["e_mart"], "probability", "",
                    "INFO" if inds[cid]["e_mart"] > core.TOL_MART else "PASS",
                    "|E[P(C|y1,y2)] - P(C)| under the independence arithmetic: it is not a coherent "
                    "Bayesian model, so it fails the identity a reportable EIG must satisfy")

        w = {c: claims[c]["weight"] for c in cids}
        for cid in cids:
            t = terms[cid]
            add(pid, role, cid, "I(C;Y_first)", t["I1"], "bits", w[cid] * t["I1"], "PASS",
                "H(P(C)) - E_{Y_first}[H(P(C|y))] on %s's %d target edges; same branch enumeration as model2/model.py::design_eig"
                % (d1["id"], len(tb["ids1"])))
            add(pid, role, cid, "I(C;Y_second)", t["I2"], "bits", w[cid] * t["I2"], "PASS",
                "same on %s's %d target edges" % (d2["id"], len(tb["ids2"])))
            add(pid, role, cid, "I(C;Y_second|Y_first)", t["C21"], "bits", w[cid] * t["C21"], "PASS",
                "E_{Y1}[I(C;Y2|Y1=y)] = I(C;Y1,Y2) - I(C;Y1); joint conditioned on the state of %s"
                % ("+".join(tb["shared"]) or "no shared edge"))
            add(pid, role, cid, "I(C;Y_first|Y_second)", t["C12"], "bits", w[cid] * t["C12"], "PASS",
                "mirror order, same joint")
            add(pid, role, cid, "I(C;Y_first,Y_second)", t["Ij"], "bits", w[cid] * t["Ij"], "PASS",
                "H(P(C)) - E_{joint}[H(P(C|y1,y2))]; the shared edge takes both likelihoods once each")
            add(pid, role, cid, "overlap", t["overlap"], "bits", w[cid] * t["overlap"], "PASS",
                "co-information I(C;Y_first) - I(C;Y_first|Y_second) = I(C;Y_second) - I(C;Y_second|Y_first): "
                "the information the two designs share about C")
            add(pid, role, cid, "overlap_fraction_of_I_second",
                t["overlap_frac"] if t["overlap_frac"] is not None else "", "fraction", "",
                "PASS" if t["overlap_frac"] is not None else "NA",
                "overlap / I(C;Y_second); NA when I(C;Y_second) is zero within TOL_MART")
            add(pid, role, cid, "I(C;Y_second|Y_first)_over_I(C;Y_second)",
                t["cond_over_marginal"] if t["cond_over_marginal"] is not None else "", "fraction", "",
                "PASS" if t["cond_over_marginal"] is not None else "NA",
                "how much of the second design's marginal gain survives the first design")
            if role == "reported_pair":
                ind = inds[cid]
                add(pid, role, cid, "forced_independence[identity]_cond_gain", t["I2"], "bits", w[cid] * t["I2"], "PASS",
                    "deliberate zero-overlap control, not a consequence of independence (counter-example: independent fair binary Y1,Y2 with C=Y1 XOR Y2 give I(C;Y2)=0 but I(C;Y2|Y1)=1 bit); in this construction it forces I(C;Y2|Y1)=I(C;Y2) and declares the overlap zero")
                add(pid, role, cid, "forced_independence[doublecount]_joint", ind["Ij"], "bits", w[cid] * ind["Ij"], "PASS",
                    "product-marginals joint P1(y1)P2(y2), shared edge updated by both outcomes as independent evidence")
                add(pid, role, cid, "forced_independence[doublecount]_cond_gain", ind["C21"], "bits", w[cid] * ind["C21"], "PASS",
                    "that joint's conditional gain, i.e. the number an independence assumption actually produces")
                add(pid, role, cid, "forced_independence[doublecount]_inflation", ind["C21"] - t["C21"],
                    "bits", w[cid] * (ind["C21"] - t["C21"]), "PASS",
                    "doublecount conditional gain minus the dependence-correct one")
                for c2, base in (("I(C;Y_first)", "I1"), ("I(C;Y_second)", "I2")):
                    pass
        if role == "reported_pair":
            rep = dict(pid=pid, tb=tb, terms=terms, ind=inds, w=w, d1=d1, d2=d2)
        else:
            L.append("")
            L.append("   reference pair %s (%s,%s): no shared target edge, so the joint is the product"
                     % (pid, d1["id"], d2["id"]))
            L.append("     %-4s %11s %11s %11s %11s %11s" % ("claim", "I(Y1)", "I(Y2)", "I(Y2|Y1)", "I(Y1|Y2)", "overlap"))
            for cid in cids:
                t = terms[cid]
                chk_le("%s %s|joint is exactly the product of the margins" % (pid, cid), t["prod_dev"], core.TOL_MART)
                L.append("     %-4s %11.8f %11.8f %11.8f %11.8f %+11.3e"
                         % (cid, t["I1"], t["I2"], t["C21"], t["C12"], t["overlap"]))

    # weighted totals and the main table
    tb, terms, inds, w = rep["tb"], rep["terms"], rep["ind"], rep["w"]
    wsum = {}
    for k in ("I1", "I2", "C21", "C12", "Ij", "overlap"):
        wsum[k] = sum(w[c] * terms[c][k] for c in cids)
    for k in ("Ij", "C21", "C12"):
        wsum["ind_" + k] = sum(w[c] * inds[c][k] for c in cids)
    for metric, key in (("I(C;Y_first)", "I1"), ("I(C;Y_second)", "I2"),
                        ("I(C;Y_second|Y_first)", "C21"), ("I(C;Y_first|Y_second)", "C12"),
                        ("I(C;Y_first,Y_second)", "Ij"), ("overlap", "overlap"),
                        ("forced_independence[identity]_cond_gain", "I2"),
                        ("forced_independence[doublecount]_joint", "ind_Ij"),
                        ("forced_independence[doublecount]_cond_gain", "ind_C21")):
        OUT.append([rep["pid"], "weighted", "ALL", rep["d1"]["id"], rep["d2"]["id"],
                    "+".join(sorted(tb["shared"])), "weighted_total:" + metric, wsum[key], "bits", "",
                    "PASS", "sum over C of claim_weight[C] (model2/assumptions.tsv) times the per-claim value"])

    # stable readability order: pair, then claim, then metric in first-appearance order
    pid_rank = {pid: i for i, (pid, _p, _r) in enumerate(pairs)}
    cid_rank = {c: i for i, c in enumerate(["C1", "C2a", "C2b", "C3", "ALL"])}
    met_rank = {}
    for row in OUT:
        met_rank.setdefault(row[6], len(met_rank))
    OUT.sort(key=lambda r: (pid_rank.get(r[0], 99), cid_rank.get(r[2], 99), met_rank[r[6]],
                            0 if r[1] != "weighted" else 1))
    core.wtsv(RES / "conditional_eig.tsv",
              ["pair", "role", "claim", "first_design", "second_design", "shared_edges", "metric",
               "value", "unit", "weighted_value", "validity", "source"], OUT)

    # -------------------------------------------------------------- report txt
    T = []
    A = T.append
    A("model3 -- conditional expected information gain: self-check")
    A("=" * 96)
    A("")
    A("0. INPUTS (read-only; model2 is never written)")
    A("   model2/edges.tsv                      sha256 %s" % sha256(MODEL2 / "edges.tsv"))
    A("   model2/assumptions.tsv                sha256 %s" % sha256(MODEL2 / "assumptions.tsv"))
    A("   model2/model.py                       sha256 %s" % sha256(MODEL2 / "model.py"))
    A("   model2/results/eig_by_claim_share.tsv sha256 %s" % sha256(M2_EIG))
    A("   model3/assumptions_addendum.tsv       sha256 %s" % sha256(ADDENDUM))
    A("   edges %d, observations %d, designs %d, claims %d, seed %d, MC draws %d"
      % (M["ne"], len(recs), len(M["designs"]), len(claims), seed, n_mc))
    A("   tolerances reused from model2/model.py: normalisation %.0e, martingale %.0e, KL %.0e"
      % (core.TOL_NORM, core.TOL_MART, core.TOL_KL))
    A("   new numeric constants in model3: 0.  The pair, the shared-edge policy, both")
    A("   independence reference readings, the MC draw count and its tolerance are rows of")
    A("   assumptions_addendum.tsv; every other number still comes from model2's two TSVs.")
    A("")
    A("1. WHAT IS COMPUTED")
    A("   I(C;Y_D2|Y_D1) = E_{Y_D1}[ I(C;Y_D2|Y_D1=y) ] = I(C;Y_D1,Y_D2) - I(C;Y_D1)")
    A("   I(C;Y_D1|Y_D2) = I(C;Y_D1,Y_D2) - I(C;Y_D2)")
    A("   overlap         = I(C;Y_D2) - I(C;Y_D2|Y_D1) = the co-information of (C;Y_D1;Y_D2)")
    A("   information     = H(P(C)) - E_y[H(P(C|y))], same expression evaluator as model2")
    A("")
    A("2. HOW THE DEPENDENCE IS MODELLED")
    A("   %s targets {%s};  %s targets {%s}" % (rep["d1"]["id"], ", ".join(tb["ids1"]),
                                               rep["d2"]["id"], ", ".join(tb["ids2"])))
    A("   shared target edges: %s   (the intersection, read off the two target sets)" % ("+".join(tb["shared"])))
    A("   P(y1,y2) = sum_b P(b) P(y1|b) P(y2|b) over the state b of the shared edges; each")
    A("   design keeps its own tempered detection model on every target edge, so given b the")
    A("   two outcomes are conditionally independent, and the shared edge takes BOTH")
    A("   likelihoods once each in the posterior.  Neither outcome is an independent draw.")
    A("   Conditioning on C instead of on b would be wrong as well: C is an AND over edges,")
    A("   so given C even the designs' private measurements become dependent.")
    A("   Dependence actually present in this pair: total variation between the joint and")
    A("   the product of the margins = %.6f (max cell difference %.6f)."
      % (terms["C2a"]["tv"], max(terms[c]["prod_dev"] for c in cids)))
    A("")
    A("3. NUMBERS (bits; results/conditional_eig.tsv)")
    A("   %-4s %6s %12s %12s %14s %14s %12s %12s %7s"
      % ("claim", "w", "I(C;Y1)", "I(C;Y2)", "I(C;Y2|Y1)", "I(C;Y1|Y2)", "I(C;Y1Y2)", "overlap", "ovlp%"))
    for cid in cids:
        t = terms[cid]
        A("   %-4s %6.4f %12.6f %12.6f %14.6f %14.6f %12.6f %12.6f %7s"
          % (cid, w[cid], t["I1"], t["I2"], t["C21"], t["C12"], t["Ij"], t["overlap"],
             ("%.1f" % (100 * t["overlap_frac"])) if t["overlap_frac"] is not None else "NA"))
    A("   %-4s %6.4f %12.6f %12.6f %14.6f %14.6f %12.6f %12.6f"
      % ("SUM", 1.0, wsum["I1"], wsum["I2"], wsum["C21"], wsum["C12"], wsum["Ij"], wsum["overlap"]))
    A("   (SUM = the weighted totals: sum_C claim_weight[C] * value_C; the same nine totals are")
    A("   written to conditional_eig.tsv as weighted_total rows.)")
    A("   where the weighted conditional gain comes from, and how much of each claim's own")
    A("   second-design value survives the first design:")
    A("     %-5s %14s %10s %14s %10s" % ("claim", "w*I(Y2|Y1)", "share", "w*overlap", "overlap share"))
    for cid in cids:
        t = terms[cid]
        A("     %-5s %14.8f %9s %14.8f %9s"
          % (cid, w[cid] * t["C21"],
             ("%.1f%%" % (100 * w[cid] * t["C21"] / wsum["C21"])) if abs(wsum["C21"]) > core.TOL_MART else "NA",
             w[cid] * t["overlap"],
             ("%.1f%%" % (100 * w[cid] * t["overlap"] / wsum["overlap"])) if abs(wsum["overlap"]) > core.TOL_MART else "NA"))
    A("   per-claim: P(C) and the range of the posterior claim probability over the joint")
    for cid in cids:
        t = terms[cid]
        A("     %-4s P(C)=%.10f  P(C|y) in [%.6f, %.6f]  H(C)=%.6f bits"
          % (cid, t["v0"], float(t["V"].min()), float(t["V"].max()), t["H0"]))
    A("")
    A("4. DEPENDENCE EVIDENCE: the shared edge %s" % "+".join(tb["shared"]))
    si = tb["shared_idx"][0]
    A("   aggregate posterior p(%s) = %.10f" % (tb["shared"][0], float(post[si])))
    A("   E[post(%s)] after %s alone   = %.10f" % (tb["shared"][0], rep["d1"]["id"], float(np.sum(tb["P1"] * tb["postmat1"][:, si]))))
    A("   E[post(%s)] after %s alone   = %.10f" % (tb["shared"][0], rep["d2"]["id"], float(np.sum(tb["P2"] * tb["postmat2"][:, si]))))
    A("   E[post(%s)] after both       = %.10f   (equal to the aggregate: martingale)"
      % (tb["shared"][0], float(np.sum(tb["Pj"] * tb["postmat"][:, :, si]))))
    j1 = tb["ids1"].index(tb["shared"][0])
    j2 = tb["ids2"].index(tb["shared"][0])
    A("   the four joint cells for %s: the dependence is visible in P_joint, not in the margins"
      % tb["shared"][0])
    A("     %-10s %14s %14s %14s" % ("y1 y2", "P_joint", "P1*P2", "post(%s)" % tb["shared"][0]))
    for y1 in (1.0, 0.0):
        for y2 in (1.0, 0.0):
            i1 = int(np.where(tb["combos1"][:, j1] == y1)[0][0])
            i2 = int(np.where(tb["combos2"][:, j2] == y2)[0][0])
            A("     %-10s %14.10f %14.10f %14.10f"
              % ("%d %d" % (y1, y2), tb["Pj"][i1, i2], tb["P1"][i1] * tb["P2"][i2], tb["postmat"][i1, i2, si]))
    A("   Monte Carlo check of the same joint from the generative process (%d draws):" % n_mc)
    A("     %-6s %14s %14s %14s %14s %14s" % ("claim", "max|Phat-P|", "d I(Y1)", "d I(Y2)", "d I(Y1Y2)", "d I(Y2|Y1)"))
    for cid in cids:
        t, mc = terms[cid], terms[cid]["mc"]
        A("     %-6s %14.3e %+14.3e %+14.3e %+14.3e %+14.3e"
          % (cid, mc["e_p"], mc["I1"] - t["I1"], mc["I2"] - t["I2"], mc["Ij"] - t["Ij"], mc["C21"] - t["C21"]))
    A("")
    A("5. FORCED-INDEPENDENCE COMPARISON (wrong on purpose)")
    A("   %-5s %13s %13s %13s %13s %13s" % ("claim", "I(Y2|Y1)", "identity", "doublecount", "inflation", "overlap"))
    for cid in cids:
        t, i = terms[cid], inds[cid]
        A("   %-5s %13.6f %13.6f %13.6f %13.6f %13.6f" % (cid, t["C21"], t["I2"], i["C21"], i["C21"] - t["C21"], t["overlap"]))
    A("   identity    = the forced-independence answer at its weakest: conditional = marginal,")
    A("                 i.e. the overlap is declared to be zero")
    A("   doublecount = the same assertion carried through the arithmetic, which also lets the")
    A("                 shared edge be updated twice as if it were two different edges")
    A("   inflation   = doublecount conditional gain minus the dependence-correct one")
    A("     %-5s %10s" % ("claim", "martingale residual of the independence arithmetic"))
    for cid in cids:
        A("     %-5s %10.3e" % (cid, inds[cid]["e_mart"]))
    A("   The weak reading is wrong by the whole overlap.  The strong reading is worse than")
    A("   wrong: the double use of one edge's likelihood makes it an incoherent model, and the")
    A("   residuals above are exactly where it stops being a distribution.  Where the claim")
    A("   does not contain the shared edge the residual vanishes, as it must.")
    A("   Note on sign: the overlap is a co-information, which can be negative but is bounded below by -H(C) and therefore by -1 bit for a binary claim.  A negative")
    A("   value is complementarity, not an error, and it is never truncated here.")
    A("")
    A("6. CONSISTENCY CHECKS")
    bad = [c for c in chk if c[4] != "PASS"]
    A("   checks run: %d   failed: %d" % (len(chk), len(bad)))
    groups = {}
    for name, value, tol, direction, status in chk:
        key = name.split("|", 1)[1] if "|" in name else name
        k = (key, tol, direction)
        g = groups.get(k)
        agg = value if g is None else (max(g[0], value) if direction == "le" else min(g[0], value))
        st = "PASS" if (agg <= tol if direction == "le" else agg >= -tol) else "FAIL"
        groups[k] = (agg, st)
    A("   %-66s %13s %9s %s" % ("check (worst case over pairs and claims)", "value", "tolerance", ""))
    for (key, tol, direction), (agg, st) in sorted(groups.items()):
        A("   %-66s %13.3e %9.0e %s" % (key, agg, tol, st))
    A("")
    A("   control against model2/results/eig_by_claim_share.tsv (must be the same numbers):")
    for cid in cids:
        t = terms[cid]
        A("     %-4s I(C;Y_%s) = %.10f  (model2 %.10f, diff %+.2e)   I(C;Y_%s) = %.10f  (model2 %.10f, diff %+.2e)"
          % (cid, rep["d1"]["id"], t["I1"], m2[(rep["d1"]["id"], cid)], t["I1"] - m2[(rep["d1"]["id"], cid)],
             rep["d2"]["id"], t["I2"], m2[(rep["d2"]["id"], cid)], t["I2"] - m2[(rep["d2"]["id"], cid)]))
    A("")
    A("   structural reference pairs (no shared target edge): the joint is then exactly the")
    A("   product of the margins (checked), while the overlap need not be zero: conditioning on")
    A("   an AND claim is itself a collider, so independent experiments still share a little")
    A("   information through it, with either sign.  These lines show the size of that effect")
    A("   and are the baseline against which the overlaps above should be read.")
    T.extend(L)
    A("")
    A("7. VERDICT: %s" % ("ALL CHECKS PASS" if not bad else "FAILED (%d)" % len(bad)))
    for name, value, tol, direction, status in bad:
        A("   FAIL %s  value %.6e  tol %.0e" % (name, value, tol))
    (RES / "conditional_eig_selfcheck.txt").write_text("\n".join(T) + "\n", encoding="utf-8")

    for line in T[24:40]:
        print(line)
    print("\nchecks %d, failed %d" % (len(chk), len(bad)))
    for b in bad:
        print("  FAIL", b)
    return 0 if not bad else 2


if __name__ == "__main__":
    sys.exit(main())
