"""R-HSA-8932327 regulators. DPP3 and AMER1 occupy the NFE2L2 site of KEAP1.

At a fixed NFE2L2 pulse compare tagged NFE2L2 and the factor left free
for its other readers with and without a DPP3 cohort, and with and
without cytosolic peroxide. Each ETGE protein takes one active
CRL3-KEAP1 assembly out of the pool that l09_keap1 engages, so free
ligase is the partner that runs short and NFE2L2 tagging sees it. The
same ligase pool is shared with the p62 and CACUL1 routes. AMER1 is
drawn from the mobile pool that also serves Wnt receptor recruitment
in l06_amer1. Each held complex keeps one ligase assembly and one
competitor, and both return on release. NFE2L2 binding itself stays in
l09_keap1. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l06_amer1 import free as amer1
from runs.contributions.l09_keap1 import ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EtgeOccupancy(Component):
    source = (
        "Reactome R-HSA-8932327, Q14145 with Q9NY33 or Q5JTC6. Hast et "
        "al. 2013 Cancer Res 73:2199 (PMID 23382044): DPP3 binds KEAP1 "
        "through an ETGE motif, displaces NRF2 and inhibits its "
        "ubiquitination. Camp et al. 2012 (PMID 22215675): WTX (AMER1) "
        "competes for KEAP1 in the same way. Lu et al. 2017 Cancer Res "
        "77:2881 (PMID 28416489), MCF7 cells: the endogenous DPP3-KEAP1 "
        "interaction is strongly induced by hydrogen peroxide. None of "
        "these gives an affinity or rate used here. "
        "Borrowed: the l09_keap1 scales, 1/(U T) encounter and 0.5/T "
        "escape, so competitor and substrate bind alike. "
        "Assumed: one competitor per dimeric assembly, binding only to "
        "ligase without NFE2L2, no ubiquitination of the competitor, "
        "and for DPP3 a basal tenth of the encounter rate that rises "
        "hyperbolically with peroxide to the full rate, half way at "
        "1 U. The gain is zero for AMER1. Held ligase is outside the "
        "free pool loss in l09_keap1, in the direction of the KEAP1 "
        "stabilization reported by Lu et al."
    )
    ligase: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(1, nonnegative=True)
    gain = parameter(0, nonnegative=True)
    half_signal = parameter(1 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    occupy = cycle(
        rate=binding * ligase * competitor * (basal + gain * signal / (half_signal + signal)),
        per_cycle=[move(1, ligase, held), spend(1, competitor)], publish_extent=True,
    )
    leave = cycle(rate=escape * held, per_cycle=[move(1, held, ligase), form(1, competitor)])


dpp3 = cell.stock(cytosol, "cytosolic_dpp3", U)
with_dpp3 = cell.stock(cytosol, "crl3_keap1_dpp3", U)
with_amer1 = cell.stock(cytosol, "crl3_keap1_amer1", U)
parts: tuple[Component, ...] = (
    EtgeOccupancy(ligase=ligase, competitor=dpp3, held=with_dpp3, signal=peroxide,
                  basal=0.1, gain=0.9).named("l10_keap1_dpp3_occupancy"),
    EtgeOccupancy(ligase=ligase, competitor=amer1, held=with_amer1,
                  signal=peroxide).named("l10_keap1_amer1_occupancy"),
    Access(pool=dpp3).named("l10_cytosolic_dpp3_access"),
    synthesis(dpp3, 0 * U / T, source="Optional DPP3 cohort. Its peptidase role is not modeled."),
    degradation(dpp3, 0.05 / T, source="Assume a 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {dpp3: 0 * U, with_dpp3: 0 * U, with_amer1: 0 * U}
