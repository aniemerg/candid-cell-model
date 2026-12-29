"""Q5MY95 RHEA:20988. Optional ENTPD8 at the cell surface.

PMID 16752921 as curated in UniProt, Mg at pH 7.5, ATP and ADP
Km 226 and 127 µM. Use this matched pair rather than the ATP value
of 81 µM from PMID 17095758. At the CD73 bath scale 1 mM/U, ATP
competes with P2X and ADP can exchange between two ectonucleotidases.
Each AMP formed through both cuts returns two extracellular phosphate
units. No cytosolic ATP draw. Buffer water and protons.
RHEA:19014 dTTP entry feeds the CD73 and CNT1 route. Count
three outside Pi per dTTP fully converted to thymidine before uptake.
MAR04183. A finite bath CTP pulse supplies CDP then CMP, releasing
two external Pi per completed chain. Compare AMP delivery to CD73
and ATP persistence at P2X with and without these competitors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nt5e import amp, dtmp
from runs.contributions.l11_entpd2 import adp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceNtpdaseEight(Component):
    source = (
        "Assume mutually exclusive nucleotide binding. PMID 17095758 "
        "supports triphosphate preference. Choose 1/T ATP turnover "
        "as for ENTPD2 and an illustrative 0.4/T for ADP."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    t3: Stock = reads_amount(U)
    t2: Stock = reads_amount(U)
    t1: Stock = reads_amount(U)
    c3: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    c1: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first_rate = parameter(1 / T, nonnegative=True)
    second_rate = parameter(0.4 / T, nonnegative=True)
    _a = tri / (0.226 * U)
    _b = di / (0.127 * U)
    # Human-GEM MAR02125 and MAR02124, model-supported dTTP and
    # dTDP substrates. Borrow adenine kinetics. Assume hydrolysis
    # ΔG°' -30.5 kJ/mol for each bond as for ATP and ADP (Lehninger
    # Principles of Biochemistry, phosphorylated compound hydrolysis
    # table). At 298 K and 1 mM/U use exp(-30500/RT)*0.001 for
    # reverse weighting, not measured ENTPD8 synthesis activity.
    _c = t3 / (0.226 * U)
    _d = t2 / (0.127 * U)
    # RHEA:64881. Assume sequential release and rebinding as in
    # Q5MY95 PMID 17095758, borrowing ATP and ADP occupancy and
    # turnover for the cytidine substrates pending matched kinetics.
    _ctp = c3 / (0.226 * U)
    _cdp = c2 / (0.127 * U)
    _available = enzyme / (1 + _a + _b + _c + _d + _ctp + _cdp)
    cytidine_first = cycle(rate=first_rate * _available * _ctp,
                           per_cycle=[move(1, c3, c2), form(1, pi)], publish_extent=True)
    cytidine_second = cycle(rate=second_rate * _available * _cdp,
                            per_cycle=[move(1, c2, c1), form(1, pi)], publish_extent=True)
    reverse = parameter(4.5e-9 / U, nonnegative=True)
    thymidine_first = cycle(rate=first_rate * _available * _c,
                           per_cycle=[move(1, t3, t2), form(1, pi)], publish_extent=True)
    thymidine_second = cycle(rate=second_rate * _available * _d,
                            per_cycle=[move(1, t2, t1), form(1, pi)], publish_extent=True)
    reform_di = cycle(rate=second_rate * _available * reverse * pi * t1 / (0.127 * U),
                      per_cycle=[move(1, t1, t2), spend(1, pi)], publish_extent=True)
    reform_tri = cycle(rate=first_rate * _available * reverse * pi * t2 / (0.226 * U),
                       per_cycle=[move(1, t2, t3), spend(1, pi)], publish_extent=True)
    first = cycle(
        rate=first_rate * _available * _a,
        per_cycle=[move(1, tri, di), form(1, pi)], publish_extent=True,
    )
    second = cycle(
        rate=second_rate * _available * _b,
        per_cycle=[move(1, di, mono), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_entpd8", U)
dttp = cell.stock(cytosol, "dttp_outside", U)
dtdp = cell.stock(cytosol, "dtdp_outside", U)
ctp = cell.stock(cytosol, "ctp_outside", U)
cdp = cell.stock(cytosol, "cdp_outside", U)
cmp = cell.stock(cytosol, "cmp_outside", U)
route = SurfaceNtpdaseEight(enzyme=active, tri=atp, di=adp, mono=amp, pi=phosphate,
                            c3=ctp, c2=cdp, c1=cmp,
                            t3=dttp, t2=dtdp, t1=dtmp)
parts: tuple[Component, ...] = (
    route, Access(pool=adp).named("extracellular_adp_access"),
    Access(pool=dtdp).named("extracellular_dtdp_access"),
    Access(pool=dtmp).named("extracellular_dtmp_access"),
    synthesis(active, 0 * U / T, source="Optional surface cohort in the extracellular pulse."),
    degradation(active, 0.1 / T, source="Borrow ENTPD2 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dttp: 0 * U, dtdp: 0 * U,
                                ctp: 0 * U, cdp: 0 * U, cmp: 0 * U}
