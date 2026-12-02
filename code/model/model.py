#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Evidence-value model v2 for the P. succinatutens porcine-functional claims.

REBUILD, not a patch. Two files are the ONLY source of structure and parameters:

    edges.tsv        the 23 edges: direction, proposition type, scope, directness,
                     prior and prior range, the studies whose evidence is already in
                     that prior, and the mapped observations (study|sign|design|domain)
    assumptions.tsv  every other number: observation detection channels, transfer
                     coefficients with their ranges, study ledger, candidate designs
                     with per-target (c, f) and cost/lambda ranges, claim weights and
                     claim expressions, Monte Carlo settings

model.py reads those two files, computes, and writes results/.  It writes no
parameter anywhere.  Change a value in a TSV, re-run, and every downstream number
moves; that round trip is verified in REPORT.md by three consecutive runs.

What is and is not reported (v1 reported both, and one of them was wrong):
  * EIG is computed ONLY on the independent-edge caliber, the single caliber in
    which the posterior mean of the claim is a martingale.  Every configuration
    that reports an EIG passes three checks (normalisation, martingale,
    entropy-difference = expected KL); a failing configuration is excluded and
    never reported.  No max(., 0) truncation exists anywhere in this file.
  * The weakest-link number is reported as an UPPER BOUND on a conjunction,
    max(0, sum p - n + 1) <= P(all) <= min(p).  It is not a probability of the
    conjunction, it is not a chain support, and it is not information.
  * The study-correlated mixture is computed as a diagnostic only and is written to
    no table.  It moves the edge marginals (it is not a re-coupling of the same
    marginals), and a correct EIG under it needs the posterior over the latent
    perturbation given the design outcome, which this file does not attempt.
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)
EDGES_PATH = ROOT / "edges.tsv"
ASSUM_PATH = ROOT / "assumptions.tsv"

CLIP_P = 1e-12          # used identically inside entropy and KL, never to hide a value
TOL_NORM = 1e-12
TOL_MART = 1e-10
TOL_KL = 1e-10


# ---------------------------------------------------------------------------
# 0. io helpers
# ---------------------------------------------------------------------------

def rtsv(path: Path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wtsv(path: Path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            row = []
            for v in r:
                if v is None:
                    row.append("")
                elif isinstance(v, (float, np.floating)):
                    x = float(v)
                    row.append("0" if x == 0 else format(x, ".10g"))
                elif isinstance(v, (int, np.integer)):
                    row.append(str(int(v)))
                else:
                    row.append(v)
            w.writerow(row)


def entropy(p):
    p = np.clip(np.asarray(p, float), CLIP_P, 1.0 - CLIP_P)
    return -(p * np.log2(p) + (1.0 - p) * np.log2(1.0 - p))


def kl_bits(p, q):
    """KL(Bern(p) || Bern(q)) in bits, with the same clipping as entropy()."""
    p = np.clip(np.asarray(p, float), CLIP_P, 1.0 - CLIP_P)
    q = np.clip(np.asarray(q, float), CLIP_P, 1.0 - CLIP_P)
    return p * np.log2(p / q) + (1.0 - p) * np.log2((1.0 - p) / (1.0 - q))


def sig(x):
    return 1.0 / (1.0 + np.exp(-x))


def logit(p):
    p = np.clip(np.asarray(p, float), CLIP_P, 1.0 - CLIP_P)
    return np.log(p / (1.0 - p))


def temper(c, f, lam):
    lam = np.clip(lam, 0.0, 1.0)
    return 0.5 + lam * (np.asarray(c, float) - 0.5), 0.5 + lam * (np.asarray(f, float) - 0.5)


# ---------------------------------------------------------------------------
# 1. expression language for claims   (  E01 & E02 | (E07 & E08)  )
# ---------------------------------------------------------------------------

_TOK = re.compile(r"[A-Za-z][A-Za-z0-9_]*|[()&|]")
_VALID_E = re.compile(r"^E[0-9]+[a-z]?$")


def parse_expr(s: str):
    toks = _TOK.findall(s)
    pos = [0]

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def take():
        t = toks[pos[0]]
        pos[0] += 1
        return t

    def atom():
        t = take()
        if t == "(":
            n = or_expr()
            if take() != ")":
                raise ValueError("unbalanced parentheses in %r" % s)
            return n
        if not _VALID_E.match(t):
            raise ValueError("bad edge token %r in %r" % (t, s))
        return ("e", t)

    def and_expr():
        n = atom()
        while peek() == "&":
            take()
            n = ("s", n, atom())
        return n

    def or_expr():
        n = and_expr()
        while peek() == "|":
            take()
            n = ("p", n, and_expr())
        return n

    n = or_expr()
    if peek() is not None:
        raise ValueError("trailing tokens in %r" % s)
    return n


def expr_edges(node, acc=None):
    acc = [] if acc is None else acc
    if node[0] == "e":
        acc.append(node[1])
    else:
        for sub in node[1:]:
            expr_edges(sub, acc)
    return acc


def eval_expr(node, p, eidx):
    """p has shape (..., NE); the expression is multilinear in the edge indicators."""
    k = node[0]
    if k == "e":
        return p[..., eidx[node[1]]]
    if k == "s":
        v = 1.0
        for sub in node[1:]:
            v = v * eval_expr(sub, p, eidx)
        return v
    v = 1.0
    for sub in node[1:]:
        v = v * (1.0 - eval_expr(sub, p, eidx))
    return 1.0 - v


# ---------------------------------------------------------------------------
# 2. the two input files
# ---------------------------------------------------------------------------

class Register:
    def __init__(self, path: Path):
        rows = rtsv(path)
        self.rows = {}
        self.order = []
        for r in rows:
            self.rows[r["parameter"]] = r
            self.order.append(r["parameter"])

    def row(self, k):
        if k not in self.rows:
            raise KeyError("assumptions.tsv has no row %r" % k)
        return self.rows[k]

    def num(self, k):
        return float(self.row(k)["value"])

    def text(self, k):
        return self.row(k)["value"]

    def rng(self, k):
        r = self.row(k)
        if r["range_low"] == "" or r["range_high"] == "":
            return None
        return float(r["range_low"]), float(r["range_high"])

    def table(self, prefix):
        out = {}
        for k in self.order:
            if k.startswith(prefix + "[") and k.endswith("]"):
                out[k[len(prefix) + 1:-1]] = self.rows[k]
        return out


def load_model():
    reg = Register(ASSUM_PATH)
    erows = rtsv(EDGES_PATH)
    eidx = {r["edge_id"]: i for i, r in enumerate(erows)}
    ne = len(erows)

    studies, lamhost, lamstrain, lamdesign, obsdet_c, obsdet_f = {}, {}, {}, {}, {}, {}
    obs_mode = {}
    for k, r in reg.table("study").items():
        cite, mdl, host, strain, tiers, scored = r["value"].split("|")
        t = [None if x.strip() in ("-", "") else int(x) for x in tiers.split(",")]
        studies[k] = dict(cite=cite, model=mdl, host=host, strain=strain,
                          tier=dict(F1=t[0], F2=t[1], F3=t[2]), scored=int(scored))
    for k, r in reg.table("lambda_host").items():
        lamhost[k] = float(r["value"])
    for k, r in reg.table("lambda_strain").items():
        lamstrain[k] = float(r["value"])
    for k, r in reg.table("lambda_design").items():
        lamdesign[k] = float(r["value"])
    for k, r in reg.table("obsdet_mode").items():
        obs_mode[k] = r["value"]
    for k, r in reg.table("obsdet_c").items():
        obsdet_c[k] = float(r["value"])
    for k, r in reg.table("obsdet_f").items():
        obsdet_f[k] = float(r["value"])

    obs = []
    for r in erows:
        raw = r["mapped_observations"].strip()
        if not raw:
            continue
        for tok in raw.split(";"):
            tok = tok.strip()
            if not tok:
                continue
            study, sign, design, domain = [x.strip() for x in tok.split("|")]
            if study not in studies:
                raise KeyError("edges.tsv names unknown study %r" % study)
            obs.append(dict(edge=r["edge_id"], ei=eidx[r["edge_id"]], study=study,
                            sign=1 if sign == "+" else -1, design=design, domain=domain))

    designs = []
    dids = sorted({self_id for self_id in
                   (re.match(r"^(D[0-9]+)_name$", k).group(1) for k in reg.order
                    if re.match(r"^(D[0-9]+)_name$", k))})
    for did in dids:
        if ("%s_completed" % did) in reg.rows and float(reg.num("%s_completed" % did)) >= 1:
            continue
        tg = []
        for k in reg.order:
            m = re.match(r"^%s_c\[(E[0-9]+[a-z]?)\]$" % did, k)
            if not m:
                continue
            e = m.group(1)
            c, f = reg.num("%s_c[%s]" % (did, e)), reg.num("%s_f[%s]" % (did, e))
            cr, fr = reg.rng("%s_c[%s]" % (did, e)), reg.rng("%s_f[%s]" % (did, e))
            tg.append(dict(edge=e, c=c, f=f, c_lo=cr[0], c_hi=cr[1], f_lo=fr[0], f_hi=fr[1]))
        designs.append(dict(id=did, name=reg.text("%s_name" % did),
                            rationale=reg.text("%s_rationale" % did),
                            measures=reg.text("%s_measures" % did),
                            lam=reg.num("%s_lambda" % did), lam_rng=reg.rng("%s_lambda" % did),
                            cost=reg.num("%s_cost" % did), cost_rng=reg.rng("%s_cost" % did),
                            targets=tg))

    claims = {}
    for cid in ("C1", "C2a", "C2b", "C3"):
        s = reg.text("claim_expr[%s]" % cid)
        alt = None
        if "claim_expr_alt[%s]" % cid in reg.rows:
            alt = reg.text("claim_expr_alt[%s]" % cid)
        claims[cid] = dict(id=cid, label=reg.text("claim_label[%s]" % cid),
                           weight=reg.num("claim_weight[%s]" % cid),
                           expr_str=s, node=parse_expr(s),
                           alt_str=alt, alt_node=parse_expr(alt) if alt else None,
                           wrange=reg.rng("claim_weight[%s]" % cid))

    return dict(reg=reg, erows=erows, eidx=eidx, ne=ne, studies=studies,
                lamhost=lamhost, lamstrain=lamstrain, lamdesign=lamdesign,
                obsdet_c=obsdet_c, obsdet_f=obsdet_f, obs_mode=obs_mode,
                obs=obs, designs=designs, claims=claims,
                priors=np.array([float(r["prior_p"]) for r in erows]),
                prior_lo=np.array([float(r["prior_range_low"]) for r in erows]),
                prior_hi=np.array([float(r["prior_range_high"]) for r in erows]),
                prior_basis=[r["prior_basis_studies"] for r in erows])


# ---------------------------------------------------------------------------
# 3. posterior over the 23 edges
# ---------------------------------------------------------------------------

def build_observations(M, q=None, lam_mult=1.0, obsdet=None):
    """Detection model per observation.  No tier is ever turned into a likelihood
    ratio: (c0, f0) describe WHAT WAS OBSERVED and are shrunk by lambda."""
    reg = M["reg"]
    qq = reg.num("q_transfer") if q is None else float(q)
    f_sign = reg.num("f_sign")
    oc = dict(M["obsdet_c"])
    of = dict(M["obsdet_f"])
    if obsdet is not None:
        oc.update(obsdet["c"])
        of.update(obsdet["f"])
    recs = []
    for o in M["obs"]:
        st = M["studies"][o["study"]]
        lh = 1.0 if o["domain"] == "biochem" else M["lamhost"][st["host"]] ** lam_mult
        ls = M["lamstrain"][st["strain"]] ** lam_mult
        ld = M["lamdesign"][o["design"]]
        lam = float(np.clip(lh * ls * ld, 0.0, 1.0))
        if M["obs_mode"][o["design"]] == "sign":
            c0, f0 = 1.0 - qq, f_sign
        else:
            c0, f0 = oc[o["design"]], of[o["design"]]
        ce, fe = temper(c0, f0, lam)
        bf = float(ce / fe) if o["sign"] > 0 else float((1.0 - ce) / (1.0 - fe))
        recs.append(dict(rec=o, edge=o["edge"], study=o["study"], sign=o["sign"],
                         design=o["design"], domain=o["domain"],
                         lam_host=lh, lam_strain=ls, lam_design=ld, lam=lam,
                         c0=c0, f0=f0, c=float(ce), f=float(fe), bf=bf))
    return recs


def posteriors(priors, recs, ne):
    logbf = np.zeros(ne)
    for r in recs:
        logbf[r["rec"]["ei"]] += math.log(r["bf"])
    post = sig(logit(priors) + logbf)
    return post, np.exp(logbf)


# ---------------------------------------------------------------------------
# 4. validity tracking -- an EIG that fails a check is never reported
# ---------------------------------------------------------------------------

class Validity:
    def __init__(self):
        self.n_checked = 0
        self.fail = []
        self.max_norm = 0.0
        self.max_mart = 0.0
        self.max_kl = 0.0
        self.worst = {}

    def note(self, where, norm, mart, kl, eig):
        self.n_checked += 1
        self.max_norm = max(self.max_norm, norm)
        self.max_mart = max(self.max_mart, mart)
        self.max_kl = max(self.max_kl, kl)
        bad = []
        if not (norm <= TOL_NORM):
            bad.append("normalisation %.3e" % norm)
        if not (mart <= TOL_MART):
            bad.append("martingale %.3e" % mart)
        if not (kl <= TOL_KL):
            bad.append("entropy-vs-KL %.3e" % kl)
        if eig < -TOL_MART:
            bad.append("negative EIG %.3e (not clipped, reported as a failure)" % eig)
        if bad:
            self.fail.append((where, "; ".join(bad)))


VALIDITY = Validity()


# ---------------------------------------------------------------------------
# 5. EIG on the only caliber where the martingale holds
# ---------------------------------------------------------------------------

def design_branches(M, design):
    tg = design["targets"]
    ids = [t["edge"] for t in tg]
    idx = np.array([M["eidx"][e] for e in ids], dtype=int)
    c = np.array([t["c"] for t in tg], float)
    f = np.array([t["f"] for t in tg], float)
    ce, fe = temper(c, f, design["lam"])
    combos = np.array(list(itertools.product([1.0, 0.0], repeat=len(ids))), float)
    return ids, idx, ce, fe, combos


def design_eig(M, design, post, claim_nodes, share=None):
    """Exact EIG = I(claim ; outcome) in bits for one design.

    Every branch y of the design's 2^k outcome set is enumerated, P(y) is formed
    from the design's own detection model, the claim is re-evaluated under the
    posterior given y, and the three identities that a reportable information
    measure must satisfy are checked on that same enumeration.  Nothing is
    truncated: EIG enters as H(P0) - E_y[H(P_y)] with no flooring, and the
    entropy-difference is compared against E_y[KL(P_y || P0)], which must be equal.
    """
    ids, idx, ce, fe, combos = design_branches(M, design)
    p = post[idx]
    Ppos = p * ce + (1.0 - p) * fe
    Pneg = p * (1.0 - ce) + (1.0 - p) * (1.0 - fe)
    lik = np.where(combos > 0, Ppos[None, :], Pneg[None, :])
    Pcombo = np.prod(lik, axis=1)
    num = p[None, :] * np.where(combos > 0, ce[None, :], 1.0 - ce[None, :])
    postmat = np.tile(post, (combos.shape[0], 1))
    postmat[:, idx] = num / lik
    norm_err = abs(float(Pcombo.sum()) - 1.0)

    out = {}
    for cid, node in claim_nodes.items():
        v0 = float(eval_expr(node, post, M["eidx"]))
        v = np.asarray(eval_expr(node, postmat, M["eidx"]), float)
        H0 = float(entropy(v0))
        H1 = float(np.sum(Pcombo * entropy(v)))
        eig = H0 - H1
        kl = float(np.sum(Pcombo * kl_bits(v, v0)))
        mart = abs(float(np.sum(Pcombo * v)) - v0)
        VALIDITY.note("%s/%s" % (design["id"], cid), norm_err, mart, abs(eig - kl), eig)
        out[cid] = dict(id=cid, eig=eig, H0=H0, p0=v0,
                        all_pos=float(v[0]), P_all_pos=float(Pcombo[0]),
                        all_neg=float(v[-1]), P_all_neg=float(Pcombo[-1]),
                        exp_post=float(np.sum(Pcombo * v)),
                        kl=kl, norm_err=norm_err, mart=mart, kl_err=abs(eig - kl),
                        n_branches=int(combos.shape[0]))
    return out


# ---------------------------------------------------------------------------
# 6. support: closed form, Frechet bounds, diagnostic mixture (not tabulated)
# ---------------------------------------------------------------------------

def cluster_matrix(M):
    clusters = {}
    for r in M["erows"]:
        ids = [x for x in r["supporting_studies"].split(";") if x and x != "none"]
        ids += [o["study"] for o in M["obs"] if o["edge"] == r["edge_id"]]
        for st in sorted(set(ids)):
            clusters.setdefault(st, set()).add(r["edge_id"])
    keys = sorted(clusters)
    A = np.zeros((M["ne"], len(keys)))
    for j, k in enumerate(keys):
        for eid in clusters[k]:
            A[M["eidx"][eid], j] = 1.0
    return A, keys


def mixture_draws(M, post, rho, s_pert, n_draw, seed):
    A, _keys = M["_clusters"]
    rng = np.random.default_rng(seed)
    zc = rng.standard_normal((n_draw, A.shape[1]))
    zo = rng.standard_normal((n_draw, M["ne"]))
    w = math.sqrt(max(rho, 0.0)) * (A @ zc.T).T + math.sqrt(max(1.0 - rho, 0.0)) * zo
    return np.clip(post[None, :] + s_pert * w, 0.001, 0.999)


def claim_support(M, post, claim_nodes, support_cfg):
    """Support of a conjunction under three calibers, plus the Frechet bracket.

    max(0, sum p - n + 1) <= P(all) <= min(p).  The upper end is attained under
    perfect positive dependence, which is exactly why min(p) is NOT a probability
    of the conjunction and cannot be called a support value or an information gain.
    """
    out = {}
    draws = None
    for cid, node in claim_nodes.items():
        ids = expr_edges(node)
        idx = [M["eidx"][i] for i in ids]
        p = post[idx]
        indep = float(eval_expr(node, post, M["eidx"]))
        lower = max(0.0, float(p.sum()) - len(ids) + 1.0)
        upper = float(p.min())
        pure_and = node[0] == "s"
        mix = None
        if support_cfg is not None:
            if draws is None:
                draws = mixture_draws(M, post, support_cfg["rho"], support_cfg["s"], support_cfg["n"], support_cfg["seed"])
            mix = float(np.mean(eval_expr(node, draws, M["eidx"])))
        out[cid] = dict(indep=indep, lower=lower, upper=upper,
                        min_edge=ids[int(np.argmin(p))], min_p=upper,
                        mixture=mix, pure_and=pure_and,
                        in_bounds=(mix is None or lower - 1e-12 <= mix <= upper + 1e-12))
    return out


# ---------------------------------------------------------------------------
# 7. one configuration of the whole model
# ---------------------------------------------------------------------------

def evaluate(M, prior_scale=1.0, lam_mult=1.0, q=None, priors=None, designs=None,
             obsdet=None, weights=None, claim_nodes=None, support_cfg=None):
    reg = M["reg"]
    lo, hi = reg.num("prior_clip_low"), reg.num("prior_clip_high")
    if priors is None:
        raw = 0.5 + prior_scale * (M["priors"] - 0.5)
    else:
        raw = np.asarray(priors, float)
    n_clip = int(np.sum((raw < lo - 1e-15) | (raw > hi + 1e-15)))
    pr = np.clip(raw, lo, hi)

    recs = build_observations(M, q=q, lam_mult=lam_mult, obsdet=obsdet)
    post, bf = posteriors(pr, recs, M["ne"])

    nodes = {cid: M["claims"][cid]["node"] for cid in M["claims"]} if claim_nodes is None else claim_nodes
    w = {cid: M["claims"][cid]["weight"] for cid in M["claims"]} if weights is None else weights
    dsg = M["designs"] if designs is None else designs

    cv = {cid: float(eval_expr(node, post, M["eidx"])) for cid, node in nodes.items()}
    eig = {d["id"]: design_eig(M, d, post, nodes) for d in dsg}
    tot = {d["id"]: sum(w[c] * eig[d["id"]][c]["eig"] for c in nodes) for d in dsg}
    per_cost = {d["id"]: tot[d["id"]] / d["cost"] for d in dsg}

    def rk(scores):
        order = sorted(scores, key=lambda k: -scores[k])
        return {k: i + 1 for i, k in enumerate(order)}, order

    rank, order = rk(tot)
    rank_c, order_c = rk(per_cost)
    sup = claim_support(M, post, nodes, support_cfg) if support_cfg is not None else None
    return dict(priors=pr, n_clip=n_clip, post=post, bf=bf, recs=recs, claims=cv, eig=eig,
                tot=tot, per_cost=per_cost, rank=rank, order=order,
                rank_c=rank_c, order_c=order_c, weights=w, nodes=nodes, support=sup)


def clone_designs(M):
    out = []
    for d in M["designs"]:
        e = dict(d)
        e["targets"] = [dict(t) for t in d["targets"]]
        out.append(e)
    return out


# ---------------------------------------------------------------------------
# 8. sensitivity: one-at-a-time over every registered design parameter,
#    then a full random draw over all registered ranges at once
# ---------------------------------------------------------------------------

def _levels(lo, hi, nominal, n=7):
    grid = list(np.linspace(float(lo), float(hi), n))
    grid.append(float(nominal))
    return sorted({round(float(x), 6) for x in grid})


def oat_specs(M):
    reg = M["reg"]
    specs = []

    for d in M["designs"]:
        for t in d["targets"]:
            e = t["edge"]

            def mk_c(did=d["id"], eid=e):
                def apply(v):
                    ds = clone_designs(M)
                    for dd in ds:
                        if dd["id"] == did:
                            for tt in dd["targets"]:
                                if tt["edge"] == eid:
                                    tt["c"] = v
                    return dict(designs=ds)
                return apply

            def mk_f(did=d["id"], eid=e):
                def apply(v):
                    ds = clone_designs(M)
                    for dd in ds:
                        if dd["id"] == did:
                            for tt in dd["targets"]:
                                if tt["edge"] == eid:
                                    tt["f"] = v
                    return dict(designs=ds)
                return apply

            specs.append(dict(block="design detection (c)", name="%s_c[%s]" % (d["id"], e),
                              lo=t["c_lo"], hi=t["c_hi"], nominal=t["c"], apply=mk_c()))
            specs.append(dict(block="design false positive (f)", name="%s_f[%s]" % (d["id"], e),
                              lo=t["f_lo"], hi=t["f_hi"], nominal=t["f"], apply=mk_f()))

        def mk_lam(did=d["id"]):
            def apply(v):
                ds = clone_designs(M)
                for dd in ds:
                    if dd["id"] == did:
                        dd["lam"] = v
                return dict(designs=ds)
            return apply

        def mk_cost(did=d["id"]):
            def apply(v):
                ds = clone_designs(M)
                for dd in ds:
                    if dd["id"] == did:
                        dd["cost"] = v
                return dict(designs=ds)
            return apply

        specs.append(dict(block="design transfer (lambda)", name="%s_lambda" % d["id"],
                          lo=d["lam_rng"][0], hi=d["lam_rng"][1], nominal=d["lam"], apply=mk_lam()))
        specs.append(dict(block="relative cost", name="%s_cost" % d["id"],
                          lo=d["cost_rng"][0], hi=d["cost_rng"][1], nominal=d["cost"], apply=mk_cost()))

    ps = reg.rng("prior_scale")
    specs.append(dict(block="prior strength", name="prior_scale", lo=ps[0], hi=ps[1], nominal=1.0,
                      apply=lambda v: dict(prior_scale=v)))
    lm = reg.rng("lambda_mult")
    specs.append(dict(block="cross-system discount", name="lambda_mult", lo=lm[0], hi=lm[1], nominal=1.0,
                      apply=lambda v: dict(lam_mult=v)))
    qr = reg.rng("q_transfer")
    specs.append(dict(block="transfer discordance", name="q_transfer", lo=qr[0], hi=qr[1],
                      nominal=reg.num("q_transfer"), apply=lambda v: dict(q=v)))

    def w_apply(v):
        w = {c: M["claims"][c]["weight"] for c in M["claims"]}
        w["C2a"] = v
        w["C2b"] = max(0.0, 1.0 / 3.0 - v)
        return dict(weights=w)

    specs.append(dict(block="claim weights", name="claim_weight[C2a]", lo=0.0, hi=1.0 / 3.0,
                      nominal=M["claims"]["C2a"]["weight"], apply=w_apply))

    for k in ("MIXED_COMMUNITY", "CORRELATION"):
        for kind, src in (("c", M["obsdet_c"]), ("f", M["obsdet_f"])):
            r = reg.rng("obsdet_%s[%s]" % (kind, k))

            def mk_obs(kind=kind, k=k, src=src):
                def apply(v):
                    oc, of = dict(src), dict(M["obsdet_f"] if kind == "c" else src)
                    oc = dict(M["obsdet_c"])
                    of = dict(M["obsdet_f"])
                    (oc if kind == "c" else of)[k] = v
                    return dict(obsdet=dict(c=oc, f=of))
                return apply

            specs.append(dict(block="observation detection (%s)" % kind,
                              name="obsdet_%s[%s]" % (kind, k), lo=r[0], hi=r[1],
                              nominal=(M["obsdet_c"] if kind == "c" else M["obsdet_f"])[k],
                              apply=mk_obs()))
    return specs


def structure_variants(M):
    out = []
    for cid in ("C1", "C2b"):
        alt = M["claims"][cid]["alt_node"]
        if alt is None:
            continue
        nodes = {k: M["claims"][k]["node"] for k in M["claims"]}
        nodes[cid] = alt
        out.append(dict(block="structure", name="claim_expr_alt[%s]" % cid,
                        nominal=0.0, level=1.0, kwargs=dict(claim_nodes=nodes),
                        note=M["claims"][cid]["alt_str"]))
    return out


def oat_scan(M, base, specs):
    rows, ranks = [], {}
    for sp in specs:
        for v in _levels(sp["lo"], sp["hi"], sp["nominal"]):
            cfg = evaluate(M, **sp["apply"](v))
            ranks[(sp["name"], round(float(v), 6))] = dict(tot=cfg["tot"], rank=cfg["rank"],
                                                           per_cost=cfg["per_cost"],
                                                           rank_c=cfg["rank_c"], order=cfg["order"])
            for d in M["designs"]:
                rows.append([sp["block"], sp["name"], sp["nominal"], v, d["id"],
                             cfg["tot"][d["id"]], cfg["rank"][d["id"]],
                             cfg["per_cost"][d["id"]], cfg["rank_c"][d["id"]],
                             ">".join(cfg["order"]), ">".join(base["order"])])
    for sv in structure_variants(M):
        cfg = evaluate(M, **sv["kwargs"])
        ranks[(sv["name"], 1.0)] = dict(tot=cfg["tot"], rank=cfg["rank"],
                                        per_cost=cfg["per_cost"], rank_c=cfg["rank_c"],
                                        order=cfg["order"])
        for d in M["designs"]:
            rows.append([sv["block"], sv["name"], sv["nominal"], sv["level"], d["id"],
                         cfg["tot"][d["id"]], cfg["rank"][d["id"]],
                         cfg["per_cost"][d["id"]], cfg["rank_c"][d["id"]],
                         ">".join(cfg["order"]), ">".join(base["order"])])
    return rows, ranks


def flip_thresholds(M, base, specs, metric="tot", block_suffix=""):
    """Locate, by bisection, every point at which a pair of designs exchanges order."""
    out = []
    names = [d["id"] for d in M["designs"]]
    for sp in specs:
        grid = _levels(sp["lo"], sp["hi"], sp["nominal"])
        tot_at = {}
        for v in grid:
            tot_at[v] = evaluate(M, **sp["apply"](v))[metric]
        for a, b in itertools.combinations(names, 2):
            f = [tot_at[v][a] - tot_at[v][b] for v in grid]
            for i in range(1, len(grid)):
                if f[i - 1] == 0.0 or f[i] == 0.0 or f[i - 1] * f[i] > 0:
                    continue
                lo, hi, sgn = grid[i - 1], grid[i], np.sign(f[i - 1])
                for _ in range(48):
                    mid = 0.5 * (lo + hi)
                    t = evaluate(M, **sp["apply"](mid))[metric]
                    if (t[a] - t[b]) * sgn > 0:
                        lo = mid
                    else:
                        hi = mid
                beh = ("%s ahead below the threshold, %s above" % (a, b) if sgn > 0
                       else "%s ahead above the threshold, %s below" % (a, b))
                out.append([sp["block"] + block_suffix, sp["name"], "%s vs %s" % (a, b),
                            0.5 * (lo + hi), lo, hi, sp["nominal"], beh])
    return out


def random_scan(M, base, n_mc, seed):
    reg = M["reg"]
    rng = np.random.default_rng(seed)
    ps_rng = reg.rng("prior_scale")
    lm_rng = reg.rng("lambda_mult")
    q_rng = reg.rng("q_transfer")
    oc_rng = {k: reg.rng("obsdet_c[%s]" % k) for k in ("MIXED_COMMUNITY", "CORRELATION")}
    of_rng = {k: reg.rng("obsdet_f[%s]" % k) for k in ("MIXED_COMMUNITY", "CORRELATION")}
    names = [d["id"] for d in M["designs"]]
    rank_ev = {k: [] for k in names}
    rank_cv = {k: [] for k in names}
    tot_ev = {k: [] for k in names}
    claim_ev = {c: [] for c in M["claims"]}
    pair_inv = {}
    order_count = {}
    rows = []
    for i in range(n_mc):
        ps = float(rng.uniform(*ps_rng))
        pj = 0.5 + ps * (rng.uniform(M["prior_lo"], M["prior_hi"]) - 0.5)
        lm = float(rng.uniform(*lm_rng))
        qv = float(rng.uniform(*q_rng))
        ds = clone_designs(M)
        for d in ds:
            d["lam"] = float(rng.uniform(*d["lam_rng"]))
            d["cost"] = float(rng.uniform(*d["cost_rng"]))
            for t in d["targets"]:
                t["c"] = float(rng.uniform(t["c_lo"], t["c_hi"]))
                t["f"] = float(rng.uniform(t["f_lo"], t["f_hi"]))
        oc = {k: float(rng.uniform(*oc_rng[k])) for k in oc_rng}
        of = {k: float(rng.uniform(*of_rng[k])) for k in of_rng}
        cfg = evaluate(M, priors=pj, lam_mult=lm, q=qv, designs=ds,
                       obsdet=dict(c=oc, f=of))
        for k in names:
            rank_ev[k].append(cfg["rank"][k])
            rank_cv[k].append(cfg["rank_c"][k])
            tot_ev[k].append(cfg["tot"][k])
        for c in claim_ev:
            claim_ev[c].append(cfg["claims"][c])
        o = ">".join(cfg["order"])
        order_count[o] = order_count.get(o, 0) + 1
        for a, b in itertools.combinations(names, 2):
            same = (cfg["tot"][a] > cfg["tot"][b]) == (base["tot"][a] > base["tot"][b])
            pair_inv.setdefault((a, b), 0)
            pair_inv[(a, b)] += 0 if same else 1
        rows.append([i, ps, lm, qv] + [cfg["tot"][k] for k in names] + [cfg["rank"][k] for k in names])
    return dict(rank_ev=rank_ev, rank_cv=rank_cv, tot_ev=tot_ev, claim_ev=claim_ev,
                pair_inv=pair_inv, order_count=order_count, rows=rows, names=names, n=n_mc)


# ---------------------------------------------------------------------------
# 9. results
# ---------------------------------------------------------------------------

def sha256(path):
    h = hashlib.sha256()
    h.update(Path(path).read_bytes())
    return h.hexdigest()


def main():
    M = load_model()
    M["_clusters"] = cluster_matrix(M)
    reg = M["reg"]
    seed = int(reg.num("seed"))
    n_draw = int(reg.num("n_draw"))
    n_mc = int(reg.num("n_mc"))
    support_cfg = dict(rho=reg.num("rho"), s=reg.num("s_perturb"), n=n_draw, seed=seed + 7)
    base = evaluate(M, support_cfg=support_cfg)
    dids = [d["id"] for d in M["designs"]]
    cids = list(M["claims"].keys())

    # ---- 1 design register -------------------------------------------------
    wtsv(RES / "design_register.tsv",
         ["design_id", "name", "relative_cost", "cost_range", "transfer_lambda", "lambda_range",
          "target_edges", "target_c", "target_f", "target_ranges", "rationale", "measures"],
         [[d["id"], d["name"], d["cost"], "%.4g-%.4g" % d["cost_rng"], d["lam"],
           "%.4g-%.4g" % d["lam_rng"], ";".join(t["edge"] for t in d["targets"]),
           ";".join("%.3f" % t["c"] for t in d["targets"]),
           ";".join("%.3f" % t["f"] for t in d["targets"]),
           ";".join("%s c[%.2f,%.2f] f[%.2f,%.2f]" % (t["edge"], t["c_lo"], t["c_hi"], t["f_lo"], t["f_hi"])
                    for t in d["targets"]),
           d["rationale"], d["measures"]] for d in M["designs"]])

    # ---- 2 edge posteriors -------------------------------------------------
    obs_by_edge = {}
    for o in M["obs"]:
        obs_by_edge.setdefault(o["edge"], []).append(o)
    wtsv(RES / "edge_posteriors.tsv",
         ["edge_id", "from_node", "to_node", "relation_and_direction", "proposition_type",
          "prior_p", "prior_range", "aggregated_BF", "posterior_p", "n_observations",
          "observations", "prior_basis_studies", "source_note"],
         [[r["edge_id"], r["from_node"], r["to_node"], r["relation_and_direction"], r["proposition_type"],
           float(r["prior_p"]), "%s-%s" % (r["prior_range_low"], r["prior_range_high"]),
           base["bf"][M["eidx"][r["edge_id"]]], base["post"][M["eidx"][r["edge_id"]]],
           len(obs_by_edge.get(r["edge_id"], [])),
           ";".join("%s%s/%s/%s" % (o["study"], "+" if o["sign"] > 0 else "-", o["design"], o["domain"])
                    for o in obs_by_edge.get(r["edge_id"], [])),
           r["prior_basis_studies"], r["source_note"]] for r in M["erows"]])

    wtsv(RES / "bf_by_observation.tsv",
         ["edge_id", "study", "citation", "observed_sign", "design_class", "proposition_domain",
          "lambda_host", "lambda_strain", "lambda_design", "lambda_total",
          "c_own", "f_own", "c_effective", "f_effective", "bayes_factor"],
         [[r["edge"], r["study"], M["studies"][r["study"]]["cite"],
           "+1" if r["sign"] > 0 else "-1", r["design"], r["domain"],
           r["lam_host"], r["lam_strain"], r["lam_design"], r["lam"],
           r["c0"], r["f0"], r["c"], r["f"], r["bf"]] for r in base["recs"]])

    # ---- 3 evidence ledger (no study twice on one edge) --------------------
    shared = {}
    for r in M["erows"]:
        for o in obs_by_edge.get(r["edge_id"], []):
            shared.setdefault(o["study"], set()).add(r["edge_id"])
    rows = []
    for r in M["erows"]:
        basis = [s.strip() for s in r["prior_basis_studies"].split(";") if s.strip() and s.strip() != "none"]
        lik = sorted({o["study"] for o in obs_by_edge.get(r["edge_id"], [])})
        overlap = sorted(set(basis) & set(lik))
        rows.append([r["edge_id"], ";".join(basis) or "none", ";".join(lik) or "none",
                     ";".join(overlap) or "none", "PASS" if not overlap else "FAIL",
                     r["prior_basis_note"],
                     ";".join("%s also informs %s" % (s, ",".join(sorted(shared.get(s, set()) - {r["edge_id"]})))
                              for s in lik if len(shared.get(s, set())) > 1) or "none"])
    wtsv(RES / "evidence_ledger.tsv",
         ["edge_id", "information_already_summarised_in_the_prior", "evidence_entering_as_likelihood",
          "overlap", "double_counting_check", "prior_basis_note", "study_shared_with_other_edges"], rows)

    # ---- 4 support: closed form, Frechet bracket, mixture ------------------
    sup = base["support"]
    wtsv(RES / "claim_support.tsv",
         ["claim", "label", "n_edges", "edges", "probability_independent_caliber",
          "frechet_lower", "frechet_upper",
          "binding_edge", "binding_edge_posterior", "min_edge_is_an_upper_bound", "note"],
         [[c, M["claims"][c]["label"], len(expr_edges(M["claims"][c]["node"])),
           "&".join(expr_edges(M["claims"][c]["node"])),
           sup[c]["indep"], sup[c]["lower"], sup[c]["upper"],
           sup[c]["min_edge"], sup[c]["min_p"], "TRUE",
           "min(edge) is the Frechet UPPER end of an AND event, attained under perfect positive "
           "dependence; it is not the probability of the conjunction and it is not information. "
           "No EIG is computed from this column."] for c in cids])

    # ---- 5 C2b semantics, numerically ------------------------------------
    med = [e for e in expr_edges(M["claims"]["C2b"]["node"]) if e not in expr_edges(M["claims"]["C2a"]["node"])]
    node_med = parse_expr(" & ".join(med))
    pA = base["claims"]["C2a"]
    pAM = base["claims"]["C2b"]
    pM = float(eval_expr(node_med, base["post"], M["eidx"]))
    wtsv(RES / "claim_semantics.tsv",
         ["quantity", "value", "definition", "note"],
         [["P(C2a) administration", pA, "E03 & E18", "reported posterior"],
          ["P(mediation mechanism alone)", pM, " & ".join(med),
           "the propionate-mediation edges without the administration edges; in the independent-edge "
           "caliber this conditioning adds nothing because the edge sets are disjoint"],
          ["P(C2b) as registered", pAM, "E03 & E18 & mediation",
           "JOINT form: the mediation proposition is asserted about an improvement that is thereby asserted to exist"],
          ["P(C2b) - P(C2a)", pAM - pA, "check", "must be <= 0 in every configuration; asserted in selfcheck"],
          ["P(mediation | administration), descriptive", pAM / pA if pA > 0 else float("nan"),
           "P(C2b)/P(C2a)", "descriptive only; NOT an EIG input and NOT a claim belief"],
          ["v1's C2b", 0.0, "mediation chain without E18",
           "admitted the state 'mediation holds, dosing fails' with support; withdrawn because it "
           "contradicted C2a instead of entailing it"]])

    # ---- 6 EIG ------------------------------------------------------------
    rank, order = base["rank"], base["order"]
    rows = []
    for d in M["designs"]:
        e = base["eig"][d["id"]]
        rows.append([d["id"], d["name"], d["cost"], d["lam"], ";".join(t["edge"] for t in d["targets"]),
                     e["C1"]["eig"], e["C2a"]["eig"], e["C2b"]["eig"], e["C3"]["eig"],
                     base["tot"][d["id"]], rank[d["id"]],
                     base["per_cost"][d["id"]], base["rank_c"][d["id"]],
                     e["C2a"]["all_pos"], e["C2a"]["all_neg"], d["rationale"]])
    rows.sort(key=lambda r: r[10])
    wtsv(RES / "eig_ranking.tsv",
         ["design_id", "design", "relative_cost", "transfer_lambda", "edges_updated",
          "EIG_C1", "EIG_C2a", "EIG_C2b", "EIG_C3", "EIG_total_weighted", "rank_by_EIG",
          "EIG_per_cost", "rank_by_EIG_per_cost", "P_C2a_if_all_positive", "P_C2a_if_all_negative",
          "rationale"], rows)

    rows = []
    for d in M["designs"]:
        for c in cids:
            o = base["eig"][d["id"]][c]
            rows.append([d["id"], c, o["n_branches"], o["p0"], o["H0"], o["eig"],
                         o["P_all_pos"], o["all_pos"], o["all_pos"] - o["p0"],
                         o["P_all_neg"], o["all_neg"], o["all_neg"] - o["p0"],
                         o["exp_post"], o["norm_err"], o["mart"], o["kl"], o["kl_err"]])
    wtsv(RES / "eig_outcomes.tsv",
         ["design_id", "claim", "n_outcome_branches", "claim_posterior", "H_baseline_bits",
          "EIG_bits", "P_all_positive", "posterior_if_all_positive", "delta_if_positive",
          "P_all_negative", "posterior_if_all_negative", "delta_if_negative",
          "E_y[posterior] (martingale target = claim_posterior)",
          "normalisation_error", "martingale_error", "expected_KL_bits", "entropy_vs_KL_error"], rows)

    rows = []
    for d in M["designs"]:
        tot_w = sum(base["weights"][c] * base["eig"][d["id"]][c]["eig"] for c in cids)
        for c in cids:
            wc = base["weights"][c] * base["eig"][d["id"]][c]["eig"]
            rows.append([d["id"], c, base["weights"][c], base["eig"][d["id"]][c]["eig"], wc,
                         (wc / tot_w * 100.0) if tot_w > 0 else 0.0])
    wtsv(RES / "eig_by_claim_share.tsv",
         ["design_id", "claim", "claim_weight", "EIG_bits", "weighted_bits", "share_of_total_pct"], rows)

    # ---- 7 single perfect measurement, edge by edge ------------------------
    rows = []
    for r in M["erows"]:
        eid = r["edge_id"]
        fake = dict(id="X_" + eid, name="perfect porcine measurement of " + eid, cost=1.0, lam=1.0,
                    targets=[dict(edge=eid, c=0.99, f=0.01, c_lo=0.99, c_hi=0.99, f_lo=0.01, f_hi=0.01)],
                    rationale="", measures="", lam_rng=(1.0, 1.0), cost_rng=(1.0, 1.0))
        o = design_eig(M, fake, base["post"], base["nodes"])
        rows.append([eid, r["from_node"] + " -> " + r["to_node"],
                     base["post"][M["eidx"][eid]],
                     o["C1"]["eig"], o["C2a"]["eig"], o["C2b"]["eig"], o["C3"]["eig"],
                     sum(base["weights"][c] * o[c]["eig"] for c in cids)])
    rows.sort(key=lambda x: -x[7])
    wtsv(RES / "edge_value.tsv",
         ["edge_id", "edge", "current_posterior", "EIG_C1", "EIG_C2a", "EIG_C2b", "EIG_C3",
          "weighted_total_EIG"], rows)

    # ---- 8 leave one claim out --------------------------------------------
    rows = []
    for drop in [None] + cids:
        w = {c: (0.0 if c == drop else base["weights"][c]) for c in cids}
        sc = {d["id"]: sum(w[c] * base["eig"][d["id"]][c]["eig"] for c in cids) for d in M["designs"]}
        od = sorted(sc, key=lambda k: -sc[k])
        rows.append([drop or "none", ";".join("%s:%.4f" % (d, sc[d]) for d in od), ">".join(od),
                     od.index("D1") + 1])
    wtsv(RES / "leave_one_claim_out.tsv",
         ["claim_removed", "scores", "ordering", "rank_of_D1"], rows)
    return M, base, seed, n_draw, n_mc, support_cfg, dids, cids, node_med, pA, pM, pAM


# ---------------------------------------------------------------------------
# 10. sensitivity outputs, validity checks, figure
# ---------------------------------------------------------------------------

def run_all():
    (M, base, seed, n_draw, n_mc, support_cfg, dids, cids,
     node_med, pA, pM, pAM) = main()
    reg = M["reg"]
    specs = oat_specs(M)
    byname = {sp["name"]: sp for sp in specs}

    # ---- one-at-a-time scan over every registered design parameter --------
    rows, oat_ranks = oat_scan(M, base, specs)
    wtsv(RES / "sensitivity_oat.tsv",
         ["block", "parameter", "nominal_value", "level_tested", "design_id",
          "EIG_total_weighted", "rank_by_EIG", "EIG_per_cost", "rank_by_EIG_per_cost",
          "ordering", "nominal_ordering"], rows)

    flips = flip_thresholds(M, base, specs)
    flips += flip_thresholds(M, base, specs, metric="per_cost", block_suffix=" [per unit cost]")
    wtsv(RES / "flip_thresholds.tsv",
         ["block", "parameter", "rank_pair", "threshold_value", "bracket_low", "bracket_high",
          "nominal_value", "behaviour"], flips)

    # ---- the counterexamples named by the review, recomputed -------------
    def ds_with(**kw):
        ds = clone_designs(M)
        for name, v in kw.items():
            did, attr = name.split("__")
            for d in ds:
                if d["id"] == did:
                    d[attr] = v
        return ds

    scen = [("nominal register", dict())]
    scen.append(("D2_lambda 0.85 -> 0.50 (review counterexample)", dict(D2__lam=0.5)))
    scen.append(("D1_lambda 1.00 -> 0.50 (review counterexample)", dict(D1__lam=0.5)))
    scen.append(("both transfers at 0.50", dict(D1__lam=0.5, D2__lam=0.5)))
    rows2 = []
    for label, kw in scen:
        cfg = evaluate(M, designs=ds_with(**kw)) if kw else base
        rows2.append([label, ";".join("%s:%s" % (d, cfg["tot"][d]) for d in cfg["order"]),
                      ">".join(cfg["order"]), cfg["per_cost"] and ">".join(cfg["order_c"]),
                      cfg["tot"]["D1"], cfg["tot"]["D2"],
                      ">".join(cfg["order"][:3]),
                      "D1 below D2" if cfg["tot"]["D1"] < cfg["tot"]["D2"] else "D1 above D2"])
    wtsv(RES / "review_counterexamples.tsv",
         ["scenario", "EIG_total_weighted", "ordering_by_EIG", "ordering_by_EIG_per_cost",
          "D1_total", "D2_total", "top3_ordering", "D1_vs_D2"], rows2)

    # ---- full random draw over all registered ranges ----------------------
    rnd = random_scan(M, base, n_mc, seed + 11)
    names = rnd["names"]
    wtsv(RES / "sensitivity_random_draws.tsv",
         ["draw", "prior_scale", "lambda_mult", "q_transfer"] + ["EIG_" + k for k in names]
         + ["rank_" + k for k in names], rnd["rows"])

    rows = []
    for k in names:
        a = np.array(rnd["rank_ev"][k], float)
        b = np.array(rnd["rank_cv"][k], float)
        rows.append([k, a.mean(), np.percentile(a, 5), np.percentile(a, 95), a.min(), a.max(),
                     100.0 * float(np.mean(a == 1)), b.mean(), np.percentile(b, 5), np.percentile(b, 95),
                     100.0 * float(np.mean(b == 1)), float(np.mean(rnd["tot_ev"][k])),
                     float(np.min(rnd["tot_ev"][k])), float(np.max(rnd["tot_ev"][k]))])
    wtsv(RES / "mc_ranks.tsv",
         ["design_id", "mean_rank_EIG", "rank_EIG_p05", "rank_EIG_p95", "rank_EIG_min", "rank_EIG_max",
          "pct_first_by_EIG", "mean_rank_EIG_per_cost", "rank_cost_p05", "rank_cost_p95",
          "pct_first_by_EIG_per_cost", "mean_total_EIG", "min_total_EIG", "max_total_EIG"], rows)

    rows = sorted(rnd["order_count"].items(), key=lambda kv: -kv[1])
    wtsv(RES / "ordering_frequency.tsv", ["ordering", "draws", "share_pct"],
         [[o, n, 100.0 * n / rnd["n"]] for o, n in rows])

    rows = []
    for (a, b), n in sorted(rnd["pair_inv"].items()):
        rel = ">" if base["tot"][a] > base["tot"][b] else "<"
        rows.append([a, b, rel, n, 100.0 * n / rnd["n"],
                     "never inverts" if n == 0 else ("always inverts" if n == rnd["n"] else "flips")])
    wtsv(RES / "pairwise_inversion.tsv",
         ["design_a", "design_b", "baseline_relation", "draws_inverted", "share_pct", "verdict"], rows)

    rows = []
    for a, b in itertools.combinations([d["id"] for d in M["designs"]], 2):
        oat_par = sorted({k[0] for k, r in oat_ranks.items()
                          if (r["tot"][a] > r["tot"][b]) != (base["tot"][a] > base["tot"][b])})
        thr = [f[3] for f in flips if f[2] == "%s vs %s" % (a, b) and "[per unit cost]" not in f[0]]
        share = 100.0 * rnd["pair_inv"][(a, b)] / rnd["n"]
        rows.append([a, b, ">" if base["tot"][a] > base["tot"][b] else "<",
                     ";".join(oat_par) or "none", len(oat_par),
                     ";".join("%.4g" % t for t in sorted(set(thr))) or "none", share,
                     "INVARIANT over every scanned setting" if (not oat_par and share == 0)
                     else "FLIPS"])
    wtsv(RES / "rank_stability_summary.tsv",
         ["design_a", "design_b", "baseline_relation", "one_at_a_time_parameters_that_flip_this_pair",
          "n_such_parameters", "flip_thresholds", "share_of_random_draws_inverted_pct", "verdict"], rows)

    rows = []
    for c in cids:
        a = np.array(rnd["claim_ev"][c], float)
        rows.append([c, M["claims"][c]["label"], a.mean(), np.percentile(a, 2.5),
                     np.percentile(a, 97.5), a.min(), a.max(), base["claims"][c]])
    wtsv(RES / "claim_ranges.tsv",
         ["claim", "label", "posterior_mean_over_draws", "p2.5", "p97.5", "min", "max",
          "nominal_value"], rows)

    # ---- the E23 conflict: sign-aware vs naive, and the q sweep ----------
    naive_recs = []
    for r in build_observations(M):
        rr = dict(r)
        if r["edge"] == "E23" and r["sign"] < 0:
            rr["bf"] = r["c"] / r["f"]
        naive_recs.append(rr)
    post_naive, bf_naive = posteriors(base["priors"], naive_recs, M["ne"])
    p23_naive = float(post_naive[M["eidx"]["E23"]])
    c3_naive = float(eval_expr(M["claims"]["C3"]["node"], post_naive, M["eidx"]))
    wtsv(RES / "conflict_counterfactual.tsv",
         ["edge", "treatment", "aggregated_BF", "posterior_p", "claim_C3_posterior"],
         [["E23", "sign-aware: the contradicting Level-3 result enters as (1-c)/(1-f) < 1",
           base["bf"][M["eidx"]["E23"]], base["post"][M["eidx"]["E23"]], base["claims"]["C3"]],
          ["E23", "NAIVE counterfactual: the same concordant LR applied to both Level-3 results",
           bf_naive[M["eidx"]["E23"]], p23_naive, c3_naive]])

    qlo, qhi = reg.rng("q_transfer")
    qs = np.linspace(qlo, qhi, 21)
    p23 = np.array([evaluate(M, q=float(v))["post"][M["eidx"]["E23"]] for v in qs])
    wtsv(RES / "e23_q_sweep.tsv",
         ["q_transfer", "posterior_of_E23", "prior_of_E23"],
         [[float(v), float(w), float(base["priors"][M["eidx"]["E23"]])] for v, w in zip(qs, p23)])


    # ---- validity checks ---------------------------------------------------
    reg13 = evaluate(M, prior_scale=reg.rng("prior_scale")[1])
    sup = base["support"]
    viol_c2b = sum(1 for i in range(rnd["n"])
                   if rnd["claim_ev"]["C2b"][i] > rnd["claim_ev"]["C2a"][i] + 1e-12)
    overload = [(r["edge_id"], r["prior_basis_studies"], [o["study"] for o in M["obs"] if o["edge"] == r["edge_id"]])
                for r in M["erows"]
                if set(s.strip() for s in r["prior_basis_studies"].split(";") if s.strip() not in ("", "none"))
                & set(o["study"] for o in M["obs"] if o["edge"] == r["edge_id"])]
    mult = {c: max([expr_edges(M["claims"][c]["node"]).count(e)
                    for e in set(expr_edges(M["claims"][c]["node"]))] + [0]) for c in cids}
    mint = min(base["eig"][d][c]["eig"] for d in dids for c in cids)
    src = (Path(__file__).resolve()).read_text(encoding="utf-8").splitlines()
    i0 = next(i for i, l in enumerate(src) if l.startswith("def design_eig"))
    i1 = next(i for i in range(i0 + 1, len(src)) if src[i].startswith("def "))
    trunc_in_eig = [(i + 1, src[i].strip()) for i in range(i0, i1) if "max(" in src[i] or "maximum(" in src[i]]
    trunc_any = [(i + 1, l.strip()) for i, l in enumerate(src)
                 if "max(0" in l and "trunc_any" not in l and "banned" not in l]

    tcount = {}
    for fid in ("F1", "F2", "F3"):
        cnt = {}
        for k, s in M["studies"].items():
            t = s["tier"][fid]
            if t:
                cnt[t] = cnt.get(t, 0) + 1
        tcount[fid] = cnt
    brief = {}
    for fid in ("F1", "F2", "F3"):
        row = reg.text("brief_tier_counts[%s]" % fid)
        brief[fid] = {int(a): int(b) for a, b in (x.split(":") for x in row.split(","))}

    checks = []
    def chk(block, name, value, tol, ok, note=""):
        checks.append([block, name, value, tol, "PASS" if ok else "FAIL", note])

    chk("inputs", "edges.tsv rows", len(M["erows"]), "=23", len(M["erows"]) == 23,
        "sha256 " + sha256(EDGES_PATH)[:16])
    chk("inputs", "assumptions.tsv rows", len(reg.order), ">0", len(reg.order) > 0,
        "sha256 " + sha256(ASSUM_PATH)[:16])
    chk("inputs", "q_transfer read from assumptions.tsv", reg.num("q_transfer"), "in [0.18,0.38]",
        0.18 <= reg.num("q_transfer") <= 0.38, "no model constant holds this value")
    chk("inputs", "prior values read from edges.tsv", float(M["priors"][0]), "matches file",
        abs(M["priors"][0] - float(M["erows"][0]["prior_p"])) < 1e-15, "edge E01")
    chk("double counting", "edges whose prior basis overlaps their likelihood", len(overload),
        "=0", not overload, "the same study never enters prior and likelihood of one edge")
    chk("multilinearity", "max repeats of one edge inside a claim", max(mult.values()), "<=1",
        max(mult.values()) <= 1, str(mult))
    chk("semantics", "P(C2b) > P(C2a) at the nominal register", pAM - pA, "<=0", pAM - pA <= 1e-12,
        "C2b entails C2a by construction")
    chk("semantics", "draws violating P(C2b) <= P(C2a)", viol_c2b, "=0", viol_c2b == 0,
        "checked in all %d random draws" % rnd["n"])
    chk("EIG validity", "configurations checked (normalisation, martingale, KL)",
        VALIDITY.n_checked, ">0", VALIDITY.n_checked > 0, "each is one design x claim x configuration")
    chk("EIG validity", "max |sum_y P(y) - 1|", VALIDITY.max_norm, "<=%.0e" % TOL_NORM,
        VALIDITY.max_norm <= TOL_NORM, "")
    chk("EIG validity", "max |E_y[P(C|y)] - P(C)|", VALIDITY.max_mart, "<=%.0e" % TOL_MART,
        VALIDITY.max_mart <= TOL_MART, "posterior-mean consistency (martingale)")
    chk("EIG validity", "max |EIG - E_y[KL(P_y||P_0)]|", VALIDITY.max_kl, "<=%.0e" % TOL_KL,
        VALIDITY.max_kl <= TOL_KL, "entropy difference equals expected KL in every configuration")
    chk("EIG validity", "failed configurations", len(VALIDITY.fail), "=0", not VALIDITY.fail,
        str(VALIDITY.fail[:3]))
    chk("EIG validity", "minimum EIG over the nominal register", mint, ">=0", mint >= -TOL_MART,
        "no floor is applied; a negative value would be reported as a failure")
    chk("EIG validity", "clipping/truncation inside design_eig", len(trunc_in_eig), "=0",
        not trunc_in_eig, str(trunc_in_eig))
    banned = [x for x in trunc_any if any(t in x[1].lower() for t in ("eig", "h0", "h1", " ent", "kl"))]
    chk("EIG validity", "max(0) lines that touch a computed information quantity", len(banned), "=0",
        not banned, "%d max(0) occurrences in total: the Frechet lower bound, the claim-weight floor, "
        "and docstring text; none of them truncates a computed value" % len(trunc_any))
    chk("support", "conjunction claims whose independent-caliber value leaves the Frechet bracket",
        sum(1 for c in cids if sup[c]["pure_and"] and not (sup[c]["lower"] - 1e-12 <= sup[c]["indep"] <= sup[c]["upper"] + 1e-12)), "=0",
        all(sup[c]["lower"] - 1e-12 <= sup[c]["indep"] <= sup[c]["upper"] + 1e-12 for c in cids if sup[c]["pure_and"]),
        "max(0, sum p - n + 1) <= P(AND) <= min(p)")
    chk("support", "independent-caliber value below the Frechet lower bound",
        sum(1 for c in cids if sup[c]["indep"] < sup[c]["lower"] - 1e-12), "=0",
        all(sup[c]["indep"] >= sup[c]["lower"] - 1e-12 for c in cids), "")
    chk("priors", "edges clipped at the nominal prior_scale", base["n_clip"], "=0", base["n_clip"] == 0,
        "clip range [%.2f, %.2f]" % (reg.num("prior_clip_low"), reg.num("prior_clip_high")))
    chk("priors", "edges clipped at prior_scale = %.2f" % reg.rng("prior_scale")[1], reg13["n_clip"],
        "reported", True, "clipping is declared, not hidden")
    chk("ledger", "tier counts recomputed from the study ledger",
        ";".join("%s:%s" % (f, tcount[f]) for f in ("F1", "F2", "F3")),
        "=manuscript", tcount == brief, "matches the counts stated for Figure 3")
    chk("register", "design parameters outside their own registered range",
        sum(1 for d in M["designs"] for t in d["targets"]
            if not (t["c_lo"] <= t["c"] <= t["c_hi"] and t["f_lo"] <= t["f"] <= t["f_hi"]))
        + sum(1 for d in M["designs"] if not (d["lam_rng"][0] <= d["lam"] <= d["lam_rng"][1])
              or not (d["cost_rng"][0] <= d["cost"] <= d["cost_rng"][1])), "=0",
        all(t["c_lo"] <= t["c"] <= t["c_hi"] and t["f_lo"] <= t["f"] <= t["f_hi"]
            for d in M["designs"] for t in d["targets"])
        and all(d["lam_rng"][0] <= d["lam"] <= d["lam_rng"][1] and d["cost_rng"][0] <= d["cost"] <= d["cost_rng"][1]
                for d in M["designs"]), "every nominal value sits inside its own registered range")

    wtsv(RES / "selfcheck.tsv", ["block", "check", "value", "tolerance", "status", "note"], checks)
    npass = sum(1 for c in checks if c[4] == "PASS")
    lines = ["SELF-CHECK  (%d/%d PASS)" % (npass, len(checks)), ""]
    for b, n, v, t, s, note in checks:
        lines.append("%-6s %-58s %-28s tol %-12s %s  %s" % (s, n[:58], str(v)[:28], t, "", note[:70]))
    lines += ["", "Validity coverage: %d (design, claim, configuration) triples were checked, over "
                  "the nominal register, every one-at-a-time level and all %d random draws."
                  % (VALIDITY.n_checked, rnd["n"]),
              "max |sum_y P(y) - 1|      = %.3e" % VALIDITY.max_norm,
              "max |E_y[P(C|y)] - P(C)|  = %.3e" % VALIDITY.max_mart,
              "max |EIG - E_y KL|        = %.3e" % VALIDITY.max_kl,
              "min EIG (no floor)        = %.6f bits" % mint,
              "",
              "The weakest-link quantity is NOT an information measure: for an AND event it satisfies",
              "  max(0, sum_e p_e - n + 1) <= P(all) <= min_e p_e,",
              "and min_e p_e is the upper end, attained under perfect positive dependence. It is reported",
              "in claim_support.tsv as an upper bound and is used for no EIG and for no ranking.",
              "",
              "The study-correlated mixture is computed as a diagnostic and written to no table: it",
              "displaces the edge marginals rather than re-coupling the same ones, so it is not reported",
              "beside the independent value as an alternative dependence structure.",
              "",
              "Determinism: seed %d, mixture draws %d, random draws %d." % (seed, n_draw, rnd["n"])]
    (RES / "selfcheck.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # ---- manifest ----------------------------------------------------------
    outs = sorted(p.name for p in RES.glob("*.tsv") if p.name != "roundtrip.tsv")
    h = hashlib.sha256()
    for f in outs:
        h.update((RES / f).read_bytes())
    (RES / "run_manifest.json").write_text(json.dumps(dict(
        seed=seed, n_draw_mixture=n_draw, n_mc=n_mc,
        inputs=dict(edges="sha256:" + sha256(EDGES_PATH), assumptions="sha256:" + sha256(ASSUM_PATH)),
        n_edges=len(M["erows"]), n_observations=len(M["obs"]), n_designs=len(M["designs"]),
        results_hash="sha256:" + h.hexdigest(),
        q_transfer=reg.num("q_transfer"),
        claim_posteriors={c: base["claims"][c] for c in cids},
        totals={d: base["tot"][d] for d in dids},
        order=base["order"], order_by_cost=base["order_c"],
        numpy=np.__version__,
    ), indent=2), encoding="utf-8")

    make_figure(M, base, oat_ranks, byname, node_med, pA, pM, pAM)
    return M, base, checks, oat_ranks


NODE_XY = {
    "FIBER": (0.7, 3.4), "FERM": (2.1, 3.4), "SUC": (3.5, 3.4),
    "PATHG": (3.5, 5.0), "INFL": (3.5, 2.0),
    "PS": (5.0, 3.4), "BARPIG": (5.0, 2.0),
    "SCP": (6.5, 3.4), "SCPP": (7.8, 4.5), "PRO": (9.1, 3.4),
    "PH": (10.7, 5.25), "PATHS": (12.2, 5.25),
    "GPR": (10.7, 3.85), "NFKB": (12.0, 3.95), "HDAC": (10.7, 2.55),
    "TJ": (13.05, 4.25), "BAR": (13.6, 3.05),
    "MYC": (9.1, 2.15), "ARG": (9.1, 1.35), "FOXO": (9.1, 0.55),
    "ADIPO": (10.5, 0.55), "LIP": (11.9, 0.55),
}
NODE_LABEL = {
    "FIBER": "dietary fibre", "FERM": "fermenters\n(Bacteroidota)", "SUC": "succinate\n(luminal)",
    "PATHG": "pathogen growth", "INFL": "host inflammation\n/ diarrhoea",
    "PS": "P. succinatutens\ncolonization", "BARPIG": "barrier\n(porcine host)",
    "SCP": "scp cluster\n(type strain)\nsequence", "SCPP": "scp cluster\n(porcine isolate)\nsequence",
    "PRO": "propionate\n(active pathway)", "PH": "luminal pH\ndown", "PATHS": "pathogen\nsuppression",
    "GPR": "GPR43/GPR41", "NFKB": "NF-kB\nnuclear\ntranslocation\ndown",
    "HDAC": "HDAC\ninhibition", "TJ": "tight-junction\nproteins up",
    "BAR": "barrier\nintegrity",
    "MYC": "MYC down", "ARG": "arginine up", "FOXO": "PI3K/Akt/\nFOXO3a down",
    "ADIPO": "adipogenic\ngenes down", "LIP": "lipid\ndeposition\nreduced",
}
GROUP_COLOR = {"up": "#dfe8f1", "bug": "#fbe3c8", "path": "#f6dcdc",
               "bar": "#dcefe1", "lip": "#ece0f2"}
NODE_GROUP = dict(
    FIBER="up", FERM="up", SUC="up", PS="bug", SCP="bug", SCPP="bug", PRO="bug",
    PH="bug", PATHS="path", PATHG="path", INFL="path", BARPIG="bar",
    GPR="bar", NFKB="bar", HDAC="bar", TJ="bar", BAR="bar",
    MYC="lip", ARG="lip", FOXO="lip", ADIPO="lip", LIP="lip",
)
BYPASS = {"E17": 0.12, "E09": -0.10, "E18": 0.10, "E06": -0.15, "E05": -0.12, "E14": -0.52}
LABEL_AT = {"E17": (11.35, 2.98), "E14": (12.45, 2.50), "E15": (12.30, 4.55),
            "E12": (11.28, 4.12), "E13": (9.75, 2.80), "E11": (10.10, 3.20),
            "E08": (11.45, 5.25), "E07": (10.05, 4.60), "E18": (4.70, 2.70),
            "E10": (3.50, 2.72), "E09": (3.85, 4.28)}


def _pick(lst, n):
    if len(lst) <= n:
        return list(lst)
    return [lst[int(round(i * (len(lst) - 1) / (n - 1)))] for i in range(n)]


def make_figure(M, base, oat_ranks, byname, node_med, pA, pM, pAM):
    post, bf = base["post"], base["bf"]
    eidx = M["eidx"]
    cmap = LinearSegmentedColormap.from_list("ev", ["#a8201a", "#f2f2f2", "#146b3a"])
    short = {d["id"]: d["name"] if len(d["name"]) < 44 else d["name"][:41] + "..." for d in M["designs"]}
    short = {"D1": "D1  piglet mono-colonization", "D2": "D2  propionate blockade",
             "D3": "D3  segment perfusion", "D4": "D4  longitudinal tracking",
             "D5": "D5  in vitro competition", "D6": "D6  isolate scp alignment"}
    order = base["order"]
    cost_of = {d["id"]: d["cost"] for d in M["designs"]}

    fig = plt.figure(figsize=(15.4, 12.6), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[1.0, 0.98],
                          left=0.135, right=0.975, top=0.945, bottom=0.065,
                          hspace=0.30, wspace=0.22)
    axA = fig.add_subplot(gs[0, :])
    gsB = gs[1, 0].subgridspec(1, 2, width_ratios=[2.5, 1.0], wspace=0.30)
    axB = fig.add_subplot(gsB[0, 0])
    axB2 = fig.add_subplot(gsB[0, 1])
    axC = fig.add_subplot(gs[1, 1])

    # ---------------- panel A ----------------
    axA.set_xlim(-0.1, 14.3)
    axA.set_ylim(-0.15, 5.55)
    axA.axis("off")
    axA.set_title("A   Mechanism network, annotated edge by edge (values read from edges.tsv)\n"
                  "each edge carries (i) relation and direction, (ii) strain/host/condition scope, (iii) proposition "
                  "type - sequence, activity, association or translation, (iv) directness;  label = edge number, posterior",
                  fontsize=9.0, loc="left", pad=6)
    for r in M["erows"]:
        a, b = r["from_node"], r["to_node"]
        if a not in NODE_XY or b not in NODE_XY:
            continue
        x0, y0 = NODE_XY[a]
        x1, y1 = NODE_XY[b]
        pv = float(post[eidx[r["edge_id"]]])
        col = cmap(min(max((pv - 0.30) / 0.60, 0.0), 1.0))
        lw = 1.35 + 3.4 * min(abs(math.log2(max(bf[eidx[r["edge_id"]]], 1e-6))) / 2.0, 1.0)
        rad = BYPASS.get(r["edge_id"], 0.0)
        axA.add_patch(matplotlib.patches.FancyArrowPatch(
            (x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=10, lw=lw, color=col,
            shrinkA=30, shrinkB=30, connectionstyle="arc3,rad=%s" % rad, alpha=0.95,
            linestyle=(0, (4, 2)) if r["edge_id"] == "E23" else "-", zorder=1))
        if r["edge_id"] in LABEL_AT:
            mx, my, ha = LABEL_AT[r["edge_id"]][0], LABEL_AT[r["edge_id"]][1], "center"
        else:
            fx = 0.42 if abs(y1 - y0) < 1.3 else 0.52
            mx, my = x0 + fx * (x1 - x0), y0 + fx * (y1 - y0)
            dx, dy = (0.0, 0.135) if abs(y1 - y0) < 1.3 else (-0.30, 0.0)
            mx, my, ha = mx + dx, my + dy, ("center" if abs(y1 - y0) < 1.3 else "right")
        axA.text(mx, my, "%s  %.2f" % (r["edge_id"][1:], pv), fontsize=6.1, ha=ha, va="center", zorder=4,
                 bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.85))
    for n, (x, y) in NODE_XY.items():
        axA.text(x, y, NODE_LABEL[n], fontsize=6.2, ha="center", va="center", zorder=3,
                 bbox=dict(boxstyle="round,pad=0.30", fc=GROUP_COLOR[NODE_GROUP[n]],
                           ec="#555555", lw=0.6))
    axA.legend(handles=[
        Line2D([], [], color=cmap(0.05), lw=3.2, label="edge posterior 0.33"),
        Line2D([], [], color=cmap(0.50), lw=3.2, label="edge posterior 0.60"),
        Line2D([], [], color=cmap(0.95), lw=3.2, label="edge posterior 0.87"),
        Line2D([], [], color="#a8201a", lw=2.6, ls=(0, (4, 2)), label="E23: contradictory Level-3 results"),
        Line2D([], [], color="none", label="edge width = |log2 BF|"),
    ], loc="lower left", fontsize=6.2, frameon=False, ncol=5, bbox_to_anchor=(0.0, 0.02))
    axA.text(3.90, 1.45,
             r"$\bf{Two\ propositions,\ and\ a\ sequence/activity\ split}$" + "\n"
             "P(Function 2, administration) = E03$\\times$E18 = %.3f\n" % pA
             + "P(Function 2, mediation)      = E03$\\times$E18$\\times$chain = %.3f\n" % pAM
             + "C2b is the joint claim, so it entails C2a: P(mediation$|$administration) = %.3f\n" % (pAM / pA if pA else 0)
             + "E04 and E05 are SEQUENCE propositions (Table S2, orthology); activity is E06,\n"
               "and only E06 can be moved by a phenotype measurement",
             fontsize=6.0, va="top", color="#333333",
             bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#cccccc", lw=0.5, alpha=0.95))

    # ---------------- panel B ----------------
    cl, ccol = ["C1", "C2a", "C2b", "C3"], dict(C1="#3b5b8c", C2a="#2f8f63", C2b="#8fbf5f", C3="#9a5aa0")
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for c in cl:
        vals = np.array([base["eig"][d][c]["eig"] * base["weights"][c] for d in order])
        axB.barh(y, vals, left=left, height=0.60, color=ccol[c], edgecolor="white", lw=0.5,
                 label="%s (w=%.2f)" % (c, base["weights"][c]))
        left += vals
    for i, d in enumerate(order):
        axB.text(left[i] + 0.004, y[i],
                 "%.3f bits   rank %d   |   %.5f per cost unit" % (base["tot"][d], base["rank"][d],
                                                                  base["per_cost"][d]),
                 va="center", fontsize=6.6)
    axB.set_yticks(y)
    axB.set_yticklabels(["%s\ncost %g" % (short[d], cost_of[d]) for d in order], fontsize=6.4)
    axB.set_xlabel("expected information gain  $I(\\mathrm{claim};\\mathrm{outcome})$  in bits,\n"
                   "weighted over the four propositions (independent-edge caliber only; every validity check passes)", fontsize=6.6)
    axB.set_ylim(-0.62, len(order) - 0.38)
    axB.set_xlim(0, max(left) * 1.62)
    axB.tick_params(axis="x", labelsize=6.6)
    axB.spines[["top", "right"]].set_visible(False)
    axB.legend(fontsize=6.0, frameon=False, ncol=4, loc="lower right", title="$\\Sigma$  w$_c\\cdot$EIG$_c$",
               title_fontsize=6.0)
    axB.set_title("B   EIG ranking of the six designs, decomposed by claim", fontsize=9.0, loc="left", pad=6)

    for i, d in enumerate(order):
        cid = max(cl, key=lambda c: base["eig"][d][c]["eig"])
        o = base["eig"][d][cid]
        axB2.plot([o["all_neg"], o["all_pos"]], [y[i], y[i]], color="#999999", lw=1.1, zorder=1)
        axB2.plot([o["p0"]], [y[i]], "o", ms=4.6, mfc="white", mec="#222222", mew=0.9, zorder=3)
        axB2.plot([o["all_pos"]], [y[i]], "^", ms=5.0, color="#146b3a", zorder=4)
        axB2.plot([o["all_neg"]], [y[i]], "v", ms=5.0, color="#a8201a", zorder=4)
        axB2.text(1.04, y[i], cid, fontsize=6.0, va="center", color="#444444")
    axB2.set_xlim(0, 1)
    axB2.set_ylim(-0.62, len(order) - 0.38)
    axB2.set_yticks([])
    axB2.tick_params(axis="x", labelsize=6.4)
    axB2.set_xlabel("posterior of that claim", fontsize=6.8)
    axB2.set_title("branch posteriors of the claim\ninformed most: $\\bullet$ now,\n"
                   "$\\blacktriangle$ all positive, $\\blacktriangledown$ all negative", fontsize=5.8, pad=6)
    axB2.spines[["top", "right", "left"]].set_visible(False)

    # ---------------- panel C ----------------
    blocks = []
    for name, n in (("prior_scale", 4), ("lambda_mult", 4), ("q_transfer", 3), ("claim_weight[C2a]", 3)):
        sp = byname[name]
        blocks.append(("%s" % sp["block"], _pick(_levels(sp["lo"], sp["hi"], sp["nominal"]), n), name))
    cols = []
    for bname, lvs, pname in blocks:
        for v in lvs:
            cols.append((bname, "%s=%s" % (pname.split("[")[0].replace("claim_weight", "w"), ("%g" % v)),
                         oat_ranks[(pname, round(float(v), 6))]))
    own = []
    for d in order:
        cands = [(r["tot"][d], key) for key, r in oat_ranks.items() if key[0].startswith(d + "_")]
        tot0, key = min(cands, key=lambda kv: kv[0])
        own.append((d, key, oat_ranks[key]))
    for d, key, r in own:
        cols.append(("each design at its own\nworst registered level",
                     "%s\n%s=%g" % (d, key[0].replace(d + "_", ""), key[1]), r))

    Mn = np.zeros((len(order), len(cols)))
    for j, (_b, _l, r) in enumerate(cols):
        for i, d in enumerate(order):
            Mn[i, j] = r["rank"][d]
    cmr = LinearSegmentedColormap.from_list("rk", ["#146b3a", "#8fc79a", "#f4f4f4", "#f0a89c", "#a8201a"])
    im = axC.imshow(Mn, aspect="auto", cmap=cmr, vmin=1, vmax=len(order))
    for i in range(Mn.shape[0]):
        for j in range(Mn.shape[1]):
            axC.text(j, i, "%d" % int(Mn[i, j]), ha="center", va="center", fontsize=5.4,
                     color="white" if Mn[i, j] <= 2 or Mn[i, j] >= len(order) - 1 else "#222222")
    axC.set_xticks(range(len(cols)))
    axC.set_xticklabels([l for _b, l, _r in cols], rotation=90, fontsize=5.2)
    axC.set_yticks(range(len(order)))
    axC.set_yticklabels(order, fontsize=6.6)
    nblocks = len(set(b for b, _l, _r in cols))
    axC.set_title("C   Rank stability across %d sensitivity blocks (%d registered levels)\n"
                  "cell = rank by weighted EIG (1 = most informative, green); last block = each design at the "
                  "level of its own parameters that hurts it most" % (nblocks, len(cols)),
                  fontsize=9.0, loc="left", pad=52)
    pos = 0
    seen_blocks = []
    for b, _l, _r in cols:
        if b not in seen_blocks:
            seen_blocks.append(b)
    for b in seen_blocks:
        n = sum(1 for bb, _l, _r in cols if bb == b)
        axC.axvline(pos - 0.5, color="black", lw=0.9)
        axC.text(pos + (n - 1) / 2.0, -0.90, b.replace("\n", "  "), ha="center", va="bottom", fontsize=5.3,
                 bbox=dict(boxstyle="round,pad=0.12", fc="#f2f2f2", ec="none"))
        pos += n
    axC.axvline(pos - 0.5, color="black", lw=0.9)
    axC.set_ylim(len(order) - 0.5, -2.1)
    axC.set_xlim(-0.5, len(cols) - 0.5)
    cb = fig.colorbar(im, ax=axC, fraction=0.030, pad=0.012, ticks=list(range(1, len(order) + 1)))
    cb.ax.tick_params(labelsize=5.6)
    cb.set_label("rank", fontsize=5.8)

    # Superseded before submission: the published Figure 4 is the mechanism network
    # produced by ../figure_scripts/Figure4_network.py.  This panel set is retained
    # for provenance only, under an explicit historical name.
    _sup = ROOT / "superseded"
    _sup.mkdir(exist_ok=True)
    fig.savefig(_sup / "SUPERSEDED_Figure_model_3panel.png", dpi=300, facecolor="white")
    fig.savefig(_sup / "SUPERSEDED_Figure_model_3panel.pdf", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    M, base, checks, oat_ranks = run_all()
    bad = [c for c in checks if c[4] != "PASS"]
    if bad:
        print("SELF-CHECK FAILED (%d):" % len(bad))
        for c in bad:
            print("  ", c)
        sys.exit(2)
    print("done: %d checks pass; ranking %s" % (len(checks), ">".join(base["order"])))
