"""Follow completed subunits as passive labels along each living-cell trajectory.

Labeling is computational. The tag marks a new completed chain of just the
interrupted type, including completions on transcripts predating the split.
There is no isotope incubation, kinetic feedback or new protein production.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

from .summarize import rising, series


def labels(cell, rows, gene):
    """A linear subdivision of delivery, pairing and exchange in the host model.

    The other chain can have any age. Pairing and catalytic rates are
    insensitive to the tag. A retired complex can free its surviving
    partner, so a chain made before the split need not have been part
    of the same complex continuously.
    """
    t = series(rows, "dose_h")
    other = "qtrt2" if gene == "QTRT1" else "qtrt1"
    ctx = cell.context
    k_i = cell.program.intrinsic[cell.indices[gene]]
    k_f = (cell.config.qtrt_delivery.folding_h or 0) if gene == "QTRT1" else 0
    k_e = cell.tgt_loss
    tau = cell.config.kinetics.trna_loss_h
    trna = cell.profile.pulse.pools[1]
    total = series(rows, gene + "_total_u")
    immature = series(rows, "immature_qtrt1_u") if k_f else np.zeros_like(t)
    enzyme = series(rows, "tgt_u")
    if (
        t[0] != 0
        or np.min(enzyme) <= 0
        or not np.array_equal(enzyme, series(rows, "catalytic_tgt_u"))
    ):
        raise ValueError("The tracer needs a positive, catalytically intact post-split trajectory")
    # Rates are interpolated from the existing host. The Asn hazard per
    # enzyme already includes the observed competing substrates and q.
    inputs = PchipInterpolator(
        t,
        np.column_stack(
            (
                series(rows, "growth_h"),
                np.maximum(0, series(rows, gene + "_chains_h") / ctx.copies_per_u),
                ctx.pairing * np.maximum(0, series(rows, "free_" + other + "_u")),
                series(rows, "Asn_exchange_u_h") / (enzyme * trna),
            )
        ),
    )

    def flux(time, x):
        g, born, bind, modify = inputs(time)
        old, new, i_old, i_new, original, reformed, recent, initial, carried, rebuilt, labeled = x
        loss_i, loss_e = k_i + g, k_e + g
        pair_old = bind * (ctx.accessible_tgt * (old - i_old) - original - reformed)
        pair_new = bind * (ctx.accessible_tgt * (new - i_new) - recent)
        return [
            -loss_i * old,
            born - loss_i * new,
            -(k_f + loss_i) * i_old,
            (born if k_f else 0) - (k_f + loss_i) * i_new,
            -loss_e * original,
            pair_old - loss_e * reformed,
            pair_new - loss_e * recent,
            -(tau + g) * initial,
            modify * original - (tau + g) * carried,
            modify * reformed - (tau + g) * rebuilt,
            modify * recent - (tau + g) * labeled,
        ]

    y0 = [total[0], 0, max(0, immature[0]), 0, enzyme[0], 0, 0, rows[0]["fraction_Asn"], 0, 0, 0]
    sol = solve_ivp(flux, (t[0], t[-1]), y0, method="DOP853", t_eval=t, rtol=2e-9, atol=2e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    old, new, i_old, i_new, original, reformed, recent, initial, carried, rebuilt, labeled = sol.y
    marked = series(rows, "fraction_Asn")
    assembled = original + reformed + recent
    predicted = initial + carried + rebuilt + labeled
    # Compare the sum of tags with the full cell, including any tiny
    # negatives at the beginning of a long continued loading block.
    values = dict(
        total_error_u=max(abs(total - old - new)),
        immature_error_u=max(abs(immature - i_old - i_new)),
        assembled_error_u=max(abs(enzyme - assembled)),
        marked_error=max(abs(marked - predicted)),
        min_tagged_state_u=np.min(sol.y[:7]),
        new_chain_half_h=rising(t, new / (new + old), 0.5),
        new_complex_half_h=rising(t, 1 - original / assembled, 0.5),
        new_target_in_complex_half_h=rising(t, recent / assembled, 0.5),
        new_target_in_Asn_half_h=rising(t, labeled / predicted, 0.5),
    )
    return values, dict(
        post_completion_chain_u=new,
        post_completion_immature_u=i_new,
        original_complex_u=original,
        older_chain_paired_since_split_u=reformed,
        post_completion_paired_u=recent,
        post_completion_share=recent / assembled,
        Asn_retained=initial,
        Asn_from_original=carried,
        Asn_from_older_chain_paired_since_split=rebuilt,
        Asn_from_post_completion=labeled,
        Asn_post_completion_share=labeled / predicted,
    )


def summarize_labels(cell, rows, summary, arm):
    gene = summary["gene"]
    label = {k: summary[k] for k in ("variant", "gate", "gene")}
    label["arm"] = arm
    t = series(rows, "dose_h")
    metrics, readouts = labels(cell, rows, gene)
    whole = dict(**label, **metrics)
    points = []
    times = set(np.arange(0, 16.1, 0.5)) | set(range(18, 73, 2))
    if summary["tgt50_h"] is not None:
        times.add(summary["tgt50_h"])
    for time in sorted(times):
        point = {k: float(np.interp(time, t, y)) for k, y in readouts.items()}
        points.append(
            dict(**label, dose_h=time, at_response_half=(time == summary["tgt50_h"]), **point)
        )
        for field in ("post_completion_share", "Asn_post_completion_share"):
            if time in (4, 8, 16, 72):
                whole[f"{field}_{time:g}h"] = point[field]
            if time == summary["tgt50_h"]:
                whole[field + "_at_response_half"] = point[field]
    return whole, points
