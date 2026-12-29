"""TTBK2 opposes cytoplasmic microtubule shortening by KIF2A.

OPM-Q6IQ55-O00139. PMID 26323690 identifies direct Ser135 transfer,
weakened microtubule association and EB1/3 dependence in migrating
cells. Assume permissive end-binding proteins and rapid localization
of a dilute TTBK2 fraction at growing ends. Model loss of KIF2A end
access as complete after phosphorylation. No mitotic inference.

At equal end access compare soluble IFT74 substrate at different
TTBK2 amounts. Count polymer plus soluble in the shared tubulin balance.
Include marked KIF2A in total motor until unmarked loss, and one retained
phosphate per modified motor. Compare over a brief marking pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_cp110 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndShortening(Component):
    source = (
        "Use accessible lattice as proportional end proxy over a short "
        "interval of stable mean length. Borrow KATNAL1 unit-input "
        "extraction scale and one effective ATP per released dimer, "
        "with buffered water and nucleotide exchange. Assume 1 U lattice half-scale "
        "and unit transfer hazard at saturating lattice and unit inputs. Assume marked motor stable."
    )
    enzyme: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=limit * motor, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * enzyme * motor * atp * lattice / (1 * U + lattice),
                 per_cycle=[move(1, motor, marked), move(1, atp, adp)], publish_extent=True)
    shorten = cycle(rate=activity * motor * lattice * atp,
                    per_cycle=[move(1, lattice, dimer), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_kif2a", U)
marked = cell.stock(cytosol, "kif2a_pser135", U)
parts: tuple[Component, ...] = (
    EndShortening(enzyme=kinase, motor=active, marked=marked, lattice=polymer, dimer=soluble,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional KIF2A pulse."),
    degradation(active, 0.05 / T, source="Borrow active KATNAL1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
