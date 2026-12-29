"""Q6T4R5 with Q92558. PMID 20332100: the NHS N terminus is a
functional WAVE homology domain. It binds Abi proteins, HSPC300
(BRK1), Nap1 and Sra1. Full-length NHS suppresses lamellipod
formation, and NHS knockdown disturbs the actin network and lets
cells spread. PMID 19447104 is not used for a rate.

NHS and WAVE1 are alternative bearers of a WAVE homology domain
for the same partners. No NHS:WAVE1 complex is represented. Let
NHS take one free Brick1 chain and one WAVE-available Abi1, the
inputs nascent WASF1 needs in l01_brk1. Fewer WASF1 sets then
complete, fewer WAVE1 complexes reach Rac1 and Rac3, and less
Arp2/3 is recruited. The hold is reversible, so the partners
return when NHS falls. Nap1 and Sra1 binding by NHS and Abi2 are
left out, not set to zero.

Isoform 1 is at the apical membrane and junctions. Supply NHS for
an epithelial cohort. The route is off at zero supply. At equal
WASF1 message, Brick1 and Abi1 vary NHS and compare completed
WAVE1 sets and Arp2/3 seeds. Held counts one NHS, one BRK1 chain
and one ABI1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_brk1 import abi, chain
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WhdCompetition(Component):
    source = (
        "PMID 20332100 gives the partners and the direction, no "
        "affinity. Assumed: one Abi1 and one BRK1 per NHS, the "
        "1/(U^2 T) capture of the WASF1 step in l01_brk1 and 2 T "
        "residence. Equal capture isolates competition from affinity."
    )
    nhs: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    abi: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    build = cycle(rate=capture * nhs * chain * abi,
                  per_cycle=[move(1, nhs, held), spend(1, chain), spend(1, abi)],
                  publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, nhs), form(1, chain), form(1, abi)])


nhs = cell.stock(cytosol, "apical_nhs", U)
held = cell.stock(cytosol, "nhs_abi1_brk1", U)
parts: tuple[Component, ...] = (
    WhdCompetition(nhs=nhs, chain=chain, abi=abi, held=held).named("l01_nhs_whd_competition"),
    Access(pool=nhs).named("l01_apical_nhs_access"),
    synthesis(nhs, 0 * U / T, source="Optional epithelial NHS supply. No Translation makes it."),
    degradation(nhs, 0.05 / T, source="Assume a 20 T free lifetime. Held NHS is protected."),
)
start: dict[Stock, Quantity] = {nhs: 0 * U, held: 0 * U}
