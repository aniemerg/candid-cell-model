"""Human-GEM 2.2.0 MAR05460. Select SLC7A10:SLC3A2.
PMID 10863037 supports human Asc-1 transport and PMID 25755256
links Asc-1 to serine and glycine metabolism in mouse brain.
MAR07644 adds D-alanine, distinct from LAT2 L-alanine.
Rutter et al. (2007) mouse Asc-1 loss supports D-alanine uptake.
Assume reversible human heteroexchange without sodium. Compare
outside D-alanine present vs absent for competition with serine
and glycine delivered to the bath. D-alanine totals are conserved.
Compare SHMT1 supply and GlyT2 uptake as extracellular L-serine
varies at fixed internal glycine. Count each species across both
sides before interconversion or other transport.

MAR08734 adds D-serine. At fixed inside D-serine from SRR compare
GluD2 opening with and without bath glycine. One D-serine appears
outside per glycine entering, before racemization or elimination.

MAR09191, PMID 38582862 human Asc1/CD98hc supports facilitated
diffusion alongside exchange. Select D-serine for this mode, with
empty opposite face returning at an assumed tenth of the loaded
exchange rate. Compare bath clearance when glycine is absent.
This branch changes D-serine alone, unlike heteroexchange.

MAR05091. Asc-1 substrate specificity (Fukasawa and Nakauchi
et al., 2000) includes L-threonine. Select 10 µM in the reported
small neutral substrate range of roughly 5–20 µM, giving 0.5 U
at the alanine reference scale. Compare SNAT2 and TARS1 under
different glycine gradients. Each incoming threonine releases
a glycine without sodium expenditure by this route.

Reserve the nominal glycine/alanine occupancy of l11_asc1 first.
Apply the same remainder to both orientations here. This kinetic
priority is illustrative. Use its heterodimer supply and loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_asct1 import serine, outside as ser_out
from runs.contributions.l06_snat2 import thr, outside as thr_out
from runs.contributions.l08_grid2 import outside as ds_out
from runs.contributions.l10_srr import d_serine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_asc1 import carrier, glycine, outside, alanine, outside_ala


from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

d_in = cell.stock(cytosol, "d_alanine", U)
d_out = cell.stock(cytosol, "bath_d_alanine", U)


class AscSerine(Component):
    source = (
        "Match Asc-1 1 U glycine and 0.458 U alanine scales. Assume "
        "equal volumes, unit limiting turnover per T and 0.077 U "
        "L-serine scale from ASCT1 for comparison.  Share external serine at 2/T."
    )
    active: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    ro: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    thr_half = parameter(0.5 * U, within=(0.001, 1000))
    # Fukasawa et al. (2000), heterologous Asc-1 D-serine Km ~50 µM.
    # Proxy for both faces at 1 mM/U as for SRR. These ligand-specific
    # response scales describe occupancy, not absolute cell volumes.
    ds_half = parameter(0.05 * U, within=(0.001, 1000))
    # Equal to L-alanine as a sensitivity baseline only, 20 µM/U.
    d_half = parameter(0.458 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.077 * U, within=(0.001, 1000))
    _gi = gi / (1 * U)
    _go = go / (1 * U)
    _ai = ai / (0.458 * U)
    _ao = ao / (0.458 * U)
    _used = (_gi * _ao + _go * _ai) / (1 + _gi + _ai) / (1 + _go + _ao)
    _scale = turnover * active * (1 - _used) / (
        1 + _gi + si / half + di / d_half + ri / ds_half + ti / thr_half
    ) / (
        1 + _go + so / half + do / d_half + ro / ds_half + to / thr_half
    )
    import_thr = cycle(rate=_scale * _gi * to / thr_half,
                       per_cycle=[move(1, gi, go), move(1, to, ti)], publish_extent=True)
    export_thr = cycle(rate=_scale * _go * ti / thr_half,
                       per_cycle=[move(1, go, gi), move(1, ti, to)], publish_extent=True)
    empty_return = parameter(0.1, within=(0, 1))
    ds_in = cycle(rate=_scale * empty_return * ro / ds_half,
                  per_cycle=[move(1, ro, ri)], publish_extent=True)
    ds_out = cycle(rate=_scale * empty_return * ri / ds_half,
                   per_cycle=[move(1, ri, ro)], publish_extent=True)
    import_ds = cycle(rate=_scale * _gi * ro / ds_half,
                      per_cycle=[move(1, gi, go), move(1, ro, ri)], publish_extent=True)
    export_ds = cycle(rate=_scale * _go * ri / ds_half,
                      per_cycle=[move(1, go, gi), move(1, ri, ro)], publish_extent=True)
    import_d = cycle(rate=_scale * _gi * do / d_half,
                     per_cycle=[move(1, gi, go), move(1, do, di)], publish_extent=True)
    export_d = cycle(rate=_scale * _go * di / d_half,
                     per_cycle=[move(1, go, gi), move(1, di, do)], publish_extent=True)
    import_ser = cycle(rate=_scale * _gi * so / half,
                       per_cycle=[move(1, gi, go), move(1, so, si)], publish_extent=True)
    export_ser = cycle(rate=_scale * _go * si / half,
                       per_cycle=[move(1, go, gi), move(1, si, so)], publish_extent=True)


route = AscSerine(active=carrier, gi=glycine, go=outside, ai=alanine, ao=outside_ala, si=serine, so=ser_out,
                  di=d_in, do=d_out, ri=d_serine, ro=ds_out, ti=thr, to=thr_out)
parts: tuple[Component, ...] = (
    route, Access(pool=ser_out).named("outside_serine_access"),
    Access(pool=thr_out).named("outside_threonine_access"),
)
start: dict[Stock, Quantity] = {d_in: 0 * U, d_out: 0 * U}
