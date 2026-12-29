"""The catalytic Zn2+ is what limits CA1 and CA2: resolve apo-enzyme
loading from the cell's exchangeable zinc (R-HSA-1475436, Reactome
human release 99, "CA1:Zn2+,CA2:Zn2+ dehydrate HCO3- to CO2").

What limits the step, named in the event itself. Reactome's catalysts
are not CA1 and CA2 but CA1:Zn2+ and CA2:Zn2+ -- one catalytic zinc per
monomer, without which the enzyme does nothing. The interconversion is
already in the cell: l11_aqp6 runs CA2 hydration and its reverse
between cytosolic CO2 and bicarbonate, l06_ca1 adds the CA1 cohort with
its measured CO2 Km of 4 mM (PMID 4994926, one of this event's own
references). Both of them hold the holoenzyme as a single pool and both
say in their own notes that the metalated fraction is what they could
not resolve -- l06_ca1 "Total hepatocyte copies do not specify
holoenzyme", l11_aqp6 "Pulse of mature CA2 only unless supply is
specified". Their effective supply is zero by default, so nothing is
double counted by resolving it here: the apo cohort loads zinc and
becomes the same active pool those two components read.

Evidence for the loading step. Apo-carbonic anhydrase binds Zn(II) so
tightly and specifically that the apo protein is used as the
recognition element of ratiometric zinc biosensors sensitive to free
zinc down to picomolar concentrations (PMID 23345045). That establishes
the two distinct states and a picomolar-scale affinity; it gives no
association or dissociation rate, and none is taken from it. Because
the catalytic zinc sits in a buried site and leaves essentially only
when the protein does, loading is modelled as effectively irreversible
over this interval: the zinc leaves the pool only with the retired
enzyme, which is the same accounting l01_atp7a_lox uses for copper
leaving with degraded LOX. That irreversibility is an assumption, and
is the reason this module adds no release step.

What changes over time, and what another component sees. Supplying an
apo cohort draws exchangeable cytosolic zinc (l08_zinc) into
holoenzyme: the zinc pool and the apo pool fall as the active pool
rises. Downstream, the active pool is exactly what l11_aqp6 and
l06_ca1 read, so cytosolic bicarbonate and CO2 equilibrate faster.
That matters to everything already attached to those two pools: YRDC
makes its threonylcarbamoyl donor from this bicarbonate (l05_yrdc), the
bicarbonate transporters move it (l08_ndcbe, l08_ae4, l02_slc4a7,
l12_slc26a3, l12_prestin), the CO2 pool is the one BBOX1 fills while
making carnitine (l03_bbox1) and the one AQP6 exchanges into vesicles
(l11_aqp6). Upstream, the zinc taken is zinc not available to the
ZnT4:ZnT10 lysosomal antiport (l08_zinc) or to matrix import by
SLC30A9 (l03_slc30a9), so the competing demands on one small
exchangeable pool see it immediately.

Conditional on cell state and input. Two gates, both honest about what
this cell knows. No zinc, no holoenzyme, whatever the apo amount; and
the apo cohorts default to zero supply, as the holoenzyme pools do in
their own modules, because the measured hepatocyte totals -- CA1
3.07e4 and CA2 5.15e5 copies per cell (PMID 35579278, EV2 Tab3 rows
2978 and 2979) -- are whole-cell gene-level counts that fix neither a
compartment, an active fraction nor a scale to U. They are recorded
here and set nothing. Raise either apo supply to exercise the route;
the reference run is unchanged.

Measured, borrowed and assumed. Measured: one catalytic Zn2+ per
monomer and the apo form's picomolar zinc affinity (PMID 23345045);
the CA1 CO2 Km of 4 mM that l06_ca1 already carries. Borrowed: the
1/(U T) dilute association coefficient, the cell's standard
second-order encounter scale, used for both isoforms because nothing
distinguishes them here; and the 0.05/T apo loss, taken from the
holoenzyme lifetimes their owners assume. Assumed: equal loading for
CA1 and CA2, irreversibility over the interval, and that zinc leaving
with the retired enzyme is not recovered to the exchangeable pool --
the last of these understates zinc recycling and is the first thing to
replace if the apo cohort is made large. The one coefficient absorbs
metallochaperone involvement, if any, and any pH dependence of
loading. Zero starting amounts mean no apo enzyme present, not an
unknown amount.

Ownership is unchanged: l11_aqp6 and l06_ca1 keep the supply and
retirement of their holoenzyme pools, l08_zinc keeps the zinc pool and
now publishes its allocation, and this module owns only the two apo
cohorts and their loading.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend,
)
from runs.contributions.l06_ca1 import active as ca1
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_aqp6 import enzyme as ca2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincLoading(Component):
    """Apo-enzyme plus one exchangeable Zn2+ gives the active holoenzyme.

    One zinc leaves the exchangeable pool per monomer metalated, and the
    protein moves from the apo cohort into the pool the existing
    hydration components read. No release step: see the module note.
    """

    source = (
        "Reactome's catalysts for R-HSA-1475436 are CA1:Zn2+ and "
        "CA2:Zn2+, one catalytic zinc per monomer. Apo-CA binds Zn(II) "
        "at picomolar sensitivity, the basis of apo-CA zinc biosensors "
        "(PMID 23345045); no rate is reported there. Borrow the cell's "
        "dilute 1/(U T) encounter scale and treat the buried site as "
        "irreversible over this interval."
    )
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    metalate = cycle(
        rate=loading * apo * zinc,
        per_cycle=[spend(1, zinc), move(1, apo, holo)],
        publish_extent=True,
    )


apo1 = cell.stock(cytosol, "apo_ca1", U)
apo2 = cell.stock(cytosol, "apo_ca2", U)
parts: tuple[Component, ...] = (
    ZincLoading(apo=apo1, zinc=mobile, holo=ca1).named("l08_ca1_zinc_loading"),
    ZincLoading(apo=apo2, zinc=mobile, holo=ca2).named("l08_ca2_zinc_loading"),
    Access(pool=apo1).named("l08_apo_ca1_access"),
    Access(pool=apo2).named("l08_apo_ca2_access"),
    synthesis(apo1, 0 * U / T,
              source="Optional apo-CA1 cohort. Hepatocyte total 3.07e4 copies "
                     "(PMID 35579278 row 2978) is gene level and sets no amount; "
                     "l06_ca1 keeps its own holoenzyme pulse, zero by default."),
    synthesis(apo2, 0 * U / T,
              source="Optional apo-CA2 cohort. Hepatocyte total 5.15e5 copies "
                     "(PMID 35579278 row 2979) is gene level and sets no amount; "
                     "l11_aqp6 keeps its own holoenzyme pulse, zero by default."),
    degradation(apo1, 0.05 / T, source="Borrow the 20 T holoenzyme lifetime of l06_ca1."),
    degradation(apo2, 0.05 / T, source="Borrow the 20 T holoenzyme lifetime of l11_aqp6."),
)
# Illustrative: supply an apo cohort of either isoform against the
# standing 0.25 U exchangeable zinc and compare bicarbonate available to
# YRDC, and the CO2 left from BBOX1 carnitine synthesis, with zinc
# loading on and with the zinc pool withheld. Count each zinc once
# across the exchangeable pool, the lysosomal store and the two active
# enzyme pools, and each enzyme once across apo, active and loss.
start: dict[Stock, Quantity] = {apo1: 0 * U, apo2: 0 * U}
