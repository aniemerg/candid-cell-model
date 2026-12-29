"""O60683 PEX10 commits a stalled PEX5 receptor to the proteasome.

PMID 24662292, mammalian proteins in vitro and in cells: PEX10 is an E3
with UBE2D3 (UbcH5C), PEX12 enhances it, and the RING peroxins serve both
modes of PEX5 ubiquitination. PMID 35768507, fungal complex: when recycling
is compromised RF10 and RF12 polyubiquitylate receptors, which are degraded.
PMID 8991089, human fibroblasts: PEX5 is extremely unstable in
complementation groups 1, 4 and 8. Those groups are recalled to be PEX1,
PEX6 and PEX26, matching the motor and anchor in l08_pex5.

Start from the monoubiquitinated receptor waiting on an import site. The
site already holds one PEX2/10/12 channel (l09_pex12), so the site amount is
the ligase amount and no separate PEX10 stock is spent. PEX1/6 extraction
and this route draw on the same receptor. Less anchored motor, through
PEX26 delivery, leaves more receptor to this branch and less PEX5 for ACOT4
import. Both ends free the site for the next cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5 import available, occupied
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_per2 import ChainGrowth
from runs.contributions.l09_turnover import free
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StalledReceptorPriming(Component):
    source = (
        "No measured commitment rate. Assume first lysine transfer at "
        "0.1/(U T), a tenth of the unit-input extraction capture in "
        "l08_pex5, so recycling prevails while motor, anchor and ZFAND6 "
        "are present. The delay stands for failed extraction attempts."
    )
    waiting: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * waiting * donor,
                  per_cycle=[move(1, waiting, primed), move(1, donor, discharged)],
                  publish_extent=True)


class StalledReceptorRemoval(Component):
    source = (
        "Borrow the 1/(U T) encounter and 0.75/T completion used for "
        "other proteasome clients. Lump membrane extraction, unfolding "
        "and their ATP use, motor unresolved. Return the cysteine-linked "
        "ubiquitin and all four chain ubiquitins at completion."
    )
    finished: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(0.75 / T, nonnegative=True)
    extract = cycle(rate=encounter * finished * capacity,
                    per_cycle=[move(1, finished, held), spend(1, capacity), form(1, site)],
                    publish_extent=True)
    degrade = cycle(rate=completion * held,
                    per_cycle=[move(1, held, peptides), form(1, capacity), form(5, ub)],
                    publish_extent=True)


chain = tuple(cell.stock(cytosol, f"pex5_on_import_site_lys_ub_{i}", U) for i in range(1, 5))
held = cell.stock(cytosol, "proteasome_pex5", U)
peptides = cell.stock(cytosol, "pex5_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    StalledReceptorPriming(waiting=occupied, donor=charged, discharged=e2,
                           primed=chain[0]).named("l09_pex10_prime_pex5"),
    *(ChainGrowth(previous=chain[i], donor=charged, discharged=e2,
                  extended=chain[i + 1]).named(f"l09_pex10_extend_pex5_{i + 1}") for i in range(3)),
    StalledReceptorRemoval(finished=chain[-1], capacity=free, held=held, site=available,
                           ub=ubiquitin, peptides=peptides).named("l09_pex5_proteasome"),
)
# Compare PEX26 translation on and off at equal ACOT4 precursor supply.
# Every chain state holds one PEX5, one site and one cysteine-linked Ub
# besides its counted lysine-linked Ub. Four is a commitment proxy. PEX5
# has no tracked supply, so this branch lowers its total over the run.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chain, held, peptides)}
