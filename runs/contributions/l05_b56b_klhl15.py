"""Q15173 PPP2R5B. Abundance control of unassembled B'beta upstream
of the CLK2 route in l04_clk2.

PMID 23135275 (Oberg et al., J Biol Chem 2012, cultured cells): the
CUL3 adaptor KLHL15 binds B'beta through its Kelch domain, promotes its
ubiquitination and proteasomal loss, and leaves the A/C dimer intact.
PMID 21329884 (Rodgers et al., Mol Cell 2011) is the source of the
downstream CLK2-dependent recruitment to AKT already in l04_clk2.
PMID 8703017 reports predominantly cytoplasmic B56 beta, as does the
UniProt location. No Translation makes this protein, so one effective
supply and one first-order loss are owned here.

A cytosolic monomer pool exchanges with the nuclear pool that l04_clk2
captures with AKT1. KLHL15 ligase, when its adaptor is supplied by
l09_klhl15, withdraws monomer in competition with DCX and DCLK1 for the
same ligase, charged donor and proteasome slots. Compare nuclear
available B'beta, AKT1 attenuation extent and A/C core left for B56
alpha with and without the KLHL15 adaptor pulse. Conserved per supplied
B'beta: monomer + nuclear available + l04_clk2 intermediates + tagged +
busy + peptide equivalents + first-order loss.

Not resolved: KLHL15 acting on B'beta inside a heterotrimer (the same
paper reports binding), since the l04_clk2 holoenzyme is transient, and
the Tyr52-centred degron's affinity. All rates below are assumed or
borrowed scales in model units. Illustrative, not a prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_clk2 import b56 as nuclear
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_klhl15 import Tagging, active as ligase, donor
from runs.contributions.l09_turnover import Access, Process, free as slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class B56BetaShuttle(Component):
    source = (
        "PMID 8703017 cytoplasmic B56 beta. l04_clk2 assumes a nuclear "
        "encounter with CLK2 and the A/C core. Assume first-order exchange "
        "with a tenfold cytoplasmic bias, 1 T nuclear residence as for "
        "idle CUL3 sets in l09_spop. Absorbs carrier identity, any "
        "regulated retention and cotransport with partners."
    )
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    entry = parameter(0.1 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    inward = flow(source=cyt, target=nuc, rate=entry * cyt)
    outward = flow(source=nuc, target=cyt, rate=exit_rate * nuc)


monomer = cell.stock(cytosol, "unassembled_ppp2r5b", U)
tagged = cell.stock(cytosol, "tagged_ppp2r5b", U)
busy = cell.stock(cytosol, "proteasome_ppp2r5b", U)
products = cell.stock(cytosol, "ppp2r5b_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    B56BetaShuttle(cyt=monomer, nuc=nuclear).named("l05_ppp2r5b_shuttle"),
    # Shuttle, tagging and basal loss all draw on the monomer.
    Access(pool=monomer).named("l05_ppp2r5b_monomer_access"),
    # PMID 23135275. Borrow the l09_klhl15 unit-input transfer law with
    # no preference among DCX, DCLK1 and B'beta. One donor package each.
    Tagging(ligase=ligase, donor=donor, client=monomer, tagged=tagged).named("l05_tag_ppp2r5b"),
    Delivery(extracted=tagged, available=slots, occupied=busy).named("l05_deliver_ppp2r5b"),
    Process(bound=busy, free=slots, products=products).named("l05_process_ppp2r5b"),
    synthesis(monomer, 0.05 * U / T, source=(
        "Assumed. Match the 0.05 U/T regulator stream given to B56 alpha "
        "in l09_b56a so both compete for A/C core on equal supply. Lumps "
        "transcription, translation and folding of PPP2R5B."
    )),
    degradation(monomer, 0.1 / T, source=(
        "Assumed 10 T lifetime for KLHL15-independent loss, the scale "
        "used for assembled PP2A in l09_b56a. Its route is unknown here "
        "and is not taken from PMID 23135275."
    )),
)
# Reference start at the KLHL15-free balance, 0.05 U/T over 0.1/T. The
# nuclear amount stays with its owner l04_clk2 and fills by exchange.
start: dict[Stock, Quantity] = {
    monomer: 0.5 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
