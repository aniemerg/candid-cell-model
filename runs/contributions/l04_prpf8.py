"""Q6P2Q9, PMID 28515276. Human proteomics places PRPF8 and
EFTUD2 in cytosolic U5 assembly intermediates. Resolve one of each
in an optional pair, recruited to a supplemental U5 allotment ready
for SmE placement. This is a commitment order, not a claim that
assembly on RNA precedes chaperone contact. Later SNRNP200 availability
is handled by the existing unwinding step. No GTP turnover inferred
from incorporation of the EFTUD2 precursor.

Compare 0 and 1 U extra PRPF8 with fixed EFTUD2, RNA allotments,
SmE and PAQosome. Follow SmE committed to U4 and Pol II competition
for RPAP3. Count both partners through pair and delivery extent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l03_snrpe as loading
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class U5Commitment(Component):
    source = "Assume 1 T capture at unit partner before SmE and 2 T pair residence."
    # PMID 36322420 human PRPF8 RNase H-like domain structure
    # and PMC5461031 human PRPF8/EFTUD2 proteomics. Assume one
    # AAR2 on the pair before commitment, returning at handoff.
    # Resolve only this assembly route. No yeast helicase exclusion
    # assumed. Count held in GTP, AAR2, EFTUD2 and PRPF8 totals.
    # Compare SmE demand and free loaded EFTUD2 at matched input.
    aar2: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    # Divide the 1 T unit delay into two 0.5 T intervals.
    engage = cycle(rate=2 * capture * pair * aar2,
                   per_cycle=[move(1, pair, held), spend(1, aar2)])
    recruit = cycle(rate=2 * capture * held * remainder,
                    per_cycle=[move(1, remainder, ready), move(1, held, aar2)], publish_extent=True)


prpf8, eftud2, pair, remainder = (
    cell.stock(cytosol, name, U) for name in
    ("available_prpf8", "unassembled_eftud2", "prpf8_eftud2", "u5_without_sme_prpf8_eftud2")
)
# Q15029. Borrow the GTP-bound Snu114-Prp8 module from yeast
# (PMID 32196113). Prp8 suppresses the weak intrinsic hydrolysis.
# Assume GTP loads before stable pairing and stays through U5 use.
# Include loaded, pair and delivered U5 in the GTP inventory.
# Assume 1 T loading at unit GTP and 2 T residence on free EFTUD2,
# matching partner exchange. Compare U5 recruitment at matched
# precursor with different nucleotide supply. Closed protein pulse.
loaded = cell.stock(cytosol, "unpaired_gtp_eftud2", U)
aar2 = cell.stock(cytosol, "available_aar2", U)
held = cell.stock(cytosol, "aar2_prpf8_gtp_eftud2", U)
parts: tuple[Component, ...] = (
    CapPartner(cap=eftud2, partner=gtp, occupied=loaded,
               association=1 / (U * T)).named("eftud2_gtp_loading"),
    Access(pool=loaded).named("eftud2_gtp_access"),
    CapPartner(cap=prpf8, partner=loaded, occupied=pair,
               association=1 / (U * T)).named("prpf8_eftud2_pair"),
    Access(pool=pair).named("prpf8_eftud2_access"),
    U5Commitment(aar2=aar2, held=held, pair=pair, remainder=remainder, ready=loading.second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, prpf8, eftud2, pair, remainder)}


start.update({aar2: 1 * U, held: 0 * U})
