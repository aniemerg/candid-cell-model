"""Q9UL51. PMC2233656 inside-out patch coexpression of HCN1
and HCN2, maximum voltage shift 14 mV, half response 0.19 µM,
Hill coefficient 1.3. Map 1 µM/U as for PDE4A and approximate
the response slope by one. Supply a distinct mixed 2:2 cohort,
without inferring native stoichiometry or counting HCN1 homomers
as available subunits.

Vary PDE4D activity at equal cyclic AMP input and follow Na/K pump
demand. Conserve channels, Na and K separately. Assume rapid cAMP
binding to sparse sites with negligible ligand depletion.

OPM-Q13237-Q9UL51. PMID 21347269 reports direct cGKII
phosphorylation of HCN2 (S641 in study numbering) and a
2–5 mV negative activation shift opposing direct cGMP gating.
Assume one equivalent HCN2 mark suffices in a mixed tetramer.
Use a conditional colocalized neuronal membrane fraction of
PRKG2 without other tissue-specific clients. Compare Na entry
at matched cGMP with and without kinase. Count tetramers in
both conformations before and after transfer. One ATP to ADP
per modification with no phosphatase during this interval.
"""
from runs.contributions import l12_prkg2 as pkg
from runs.contributions.l09_turnover import Access
from cellmodel import Component, Quantity, Stock, U, flow, parameter, reads_amount
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l08_hcn1 import HcnOne
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedHcn(HcnOne):
    source = (
        "Borrow HCN1 fixed hyperpolarization, closing and independent "
        "Na and K passage. Represent the positive activation shift as "
        "a saturable twofold opening gain at that voltage. The gain "
        "is assumed, not converted from the measured voltage shift."
    )
    signal: Stock = reads_amount(U)
    half = parameter(0.19 * U, within=(0.001, 1000))
    gate = flow(source=HcnOne.closed, target=HcnOne.opened,
                rate=HcnOne.opening * HcnOne.closed * (1 + signal / (half + signal)))


class DualHcn(MixedHcn):
    source = (
        "Assume competitive, nondepleting cyclic nucleotide occupancy "
        "and tenfold weaker apparent cGMP affinity than cAMP. Use "
        "equal maximal direct opening gains at fixed voltage."
    )
    guanine: Stock = reads_amount(U)
    g_half = parameter(1.9 * U, within=(0.001, 1000))
    _load = MixedHcn.signal / MixedHcn.half + guanine / g_half
    _opening = HcnOne.opening * HcnOne.closed * (1 + _load / (1 + _load))
    gate = flow(source=HcnOne.closed, target=HcnOne.opened, rate=_opening)


class MarkedHcn(DualHcn):
    source = (
        "Test a 20% opening reduction at fixed hyperpolarization. "
        "Illustrative response to the shift without voltage conversion."
    )
    residual = parameter(0.8, within=(0, 1))
    gate = flow(source=HcnOne.closed, target=HcnOne.opened, rate=residual * DualHcn._opening)


class HcnTwoMark(pkg.ApicalMarking):
    source = (
        "Assume closed tetramers accessible to membrane kinase. Borrow "
        "l12_prkg2 dilute transfer and two independent activator sites."
    )


tagged = cell.stock(cytosol, "mixed_hcn1_hcn2_marked_closed", U)
conducting = cell.stock(cytosol, "mixed_hcn1_hcn2_marked_open", U)
closed = cell.stock(cytosol, "mixed_hcn1_hcn2_closed", U)
opened = cell.stock(cytosol, "mixed_hcn1_hcn2_open", U)
route = DualHcn(guanine=pkg.cgmp, closed=closed, opened=opened, signal=camp, no=sodium_out,
                 ni=sodium_in, ko=potassium_out, ki=potassium_in)
parts: tuple[Component, ...] = (
    route,
    HcnTwoMark(kinase=pkg.kinase, cyclic=pkg.cgmp, free=closed, marked=tagged,
               atp=pkg.atp_c, adp=pkg.adp_c),
    Access(pool=closed).named("mixed_hcn2_closed_access"),
    MarkedHcn(guanine=pkg.cgmp, closed=tagged, opened=conducting, signal=camp,
              no=sodium_out, ni=sodium_in, ko=potassium_out, ki=potassium_in),
)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U, tagged: 0 * U, conducting: 0 * U}
