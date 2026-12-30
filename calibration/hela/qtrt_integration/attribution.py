"""Read the TGT and Asn balances along two matched trajectories.

These are finite differences of the existing equations. They describe the
paths taken by the simulated cells. None of the counterfactual terms below
drives a biological stock or implies an independent intervention.
"""

import numpy as np


def integrate_linear(t, loss, forcing, initial):
    """Integrate y' = forcing - loss * y with interval means, by component."""
    dt = np.diff(t)
    z = -dt * (loss[1:] + loss[:-1]) / 2
    decay = np.exp(z)
    weight = dt * np.divide(np.expm1(z), z, out=np.ones_like(z), where=z != 0)
    increment = weight[:, None] * (forcing[1:] + forcing[:-1]) / 2
    result = np.empty_like(forcing)
    result[0] = initial
    for j, factor in enumerate(decay):
        result[j + 1] = factor * result[j] + increment[j]
    return result


def free_chains(cell, gene, t, col):
    """A positive integral for the signed free-chain balance.

    F_i = access * mature_i - E. Starting from a physically admissible
    state, its ODE cannot cross zero. Its input is accessible delivery
    plus release of the surviving partner when the other chain turns over.
    Use the opposite substrate along the actual trajectory.
    """
    other = "QTRT2" if gene == "QTRT1" else "QTRT1"
    c = cell.context
    k = cell.program.intrinsic[cell.indices[gene]]
    free = col("free_" + gene.lower() + "_u")
    partner = np.maximum(0.0, col("free_" + other.lower() + "_u"))
    entry = c.accessible_tgt * col(gene + "_ready_u_h") + (cell.tgt_loss - k) * col("tgt_u")
    loss = k + col("growth_h") + c.pairing * partner
    return integrate_linear(t, loss, entry[:, None], free[0])[:, 0]


def separate(cell, ref, model, variant):
    """Split the difference in E and modified fraction along intact pulses.

    For the product exchange law the grouping is symmetric between runs.
    The initial TGT shift propagates separately from post-dose maturation.
    Outputs include signed integration residuals at each reported time.
    """

    def pair(key):
        return np.array([(a[key], b[key]) for a, b in zip(ref, model, strict=True)]).T

    def mean(x):
        return (x[1] + x[0]) * 0.5

    def delta(x):
        return x[1] - x[0]

    t, check_t = pair("dose_h")
    if not np.array_equal(t, check_t):
        raise ValueError("Incompatible time grids")
    p = cell.profile.pulse
    c = cell.context
    if p.law != "product" or p.accessible[1] != 1.0:
        raise ValueError("Expected the fully accessible Asn pool and product law")

    growth = pair("growth_h")
    E = pair("tgt_u")
    F1, F2 = (pair(f"free_qtrt{i}_u") for i in (1, 2))
    if min(F1.min(), F2.min()) < 0 or not np.array_equal(E, pair("catalytic_tgt_u")):
        raise ValueError("This decomposition is for intact, positive free pools")
    # dE/dt = b F1 F2 - (kE + growth) E. For a difference of products,
    # Δ(xy) = mean(x) Δy + mean(y) Δx, without a small-change assumption.
    b, access = c.pairing, c.accessible_tgt
    relaxation = cell.tgt_loss + mean(growth) + b * (mean(F1) + mean(F2))
    terms = {
        "from_initial_u": np.zeros_like(t),
        "from_immature_u": -b * access * mean(F2) * delta(pair("immature_qtrt1_u")),
        "from_QTRT1_total_u": b * access * mean(F2) * delta(pair("QTRT1_total_u")),
        "from_QTRT2_total_u": b * access * mean(F1) * delta(pair("QTRT2_total_u")),
        "from_dilution_u": -mean(E) * delta(growth),
    }
    init = np.zeros(len(terms))
    init[0] = delta(E)[0]
    enzyme = integrate_linear(t, relaxation, np.column_stack(list(terms.values())), init)

    # Asn fraction x' = h(1-x) - (growth + k_loss)x.
    # h = kcat * wAsn * E * q_saturation / (Kr + shared RNA load).
    # Integrate the derivative of a triple product on the straight
    # segment joining the two inputs to split interactions symmetrically.
    def share(x, y, z):
        return delta(x) * (mean(y) * mean(z) + delta(y) * delta(z) / 12)

    x = pair("fraction_Asn")
    q = np.maximum(0, pair("q_uM"))
    sat = q / (q + p.kq)
    inv = 1.0 / (p.kr + pair("rna_load_u"))
    scale = p.kcat_h * p.weights[1]
    h = scale * E * sat * inv
    free = (1 - mean(x)) * scale
    terms_asn = {
        "from_active_tgt": free * share(E, sat, inv),
        "from_free_base": free * share(sat, E, inv),
        "from_rna_load": free * share(inv, E, sat),
        "from_cell_growth": -mean(x) * delta(growth),
    }
    attenuation = mean(h) + mean(growth) + cell.config.kinetics.trna_loss_h
    if delta(x)[0] != 0:
        raise ValueError("Use matched initial Asn fractions")
    asn = integrate_linear(t, attenuation, np.column_stack(list(terms_asn.values())), 0)
    enzyme_residual = delta(E) - enzyme.sum(axis=1)
    asn_residual = delta(x) - asn.sum(axis=1)
    for i in np.flatnonzero(np.isin(t, (0, 0.5, 1, 2, 3, 4, 5, 6, 8, 12, 16))):
        yield dict(
            variant=variant,
            dose_h=t[i],
            tgt_change_u=delta(E)[i],
            **dict(zip(terms, enzyme[i], strict=True)),
            residual_u=enzyme_residual[i],
            Asn_change=delta(x)[i],
            **dict(zip(terms_asn, asn[i], strict=True)),
            Asn_residual=asn_residual[i],
        )
