"""Two KIF18A chains make the motor that the plus-end work is counted in.

R-HSA-984631 (Reactome human release 99) is the cytosolic KIF18A dimer. Its
references PMID 11266474, 15543135, 11856727, 12062444 and 15117313 come
from the packet and are read as data. The multiplicity it names, two
KIF18A per motor, is what this module resolves.

Which process needs the assembled form. l01_kif18a runs the mitotic motor:
it reserves one terminal dimer per occupied kinetochore plus end, suppresses
plus-end dynamics there without destabilizing the end, and spends ATP for
arrival, and it already counts that unit as a dimer, naming PMID 17346968
for the dimer and PMID 20153196 for the suppression regime. Two others read
the same motor pool: l01_cenpe slows CENP-E loss while KIF18A guards the
tip, and l12_kifbp holds KIF18A in its chaperone complex beside the KIF15
tetramer. None of them could run from single chains, because
active_kif18a_motor arrives as an assembled pool whose only supply is an
optional mitotic pulse. That pulse absorbs the dimerization, which is the
step added here.

What this changes. The motor pool now responds to a chain cohort rather
than being set directly, two chains are spent per motor, and the dependence
is on the square of the chain amount, so halving the cohort cuts motor
supply fourfold at equal total protein. The competition stays downstream, at
the motor pool, which carries the single policy l01_kif18a publishes with
it; nothing else in this cell reads KIF18A chains.

Counts. Two chains per motor, counted in the KIF18A balance together with
the motor, the reserved kinetochore tip of l01_kif18a and the KIFBP-held
state. The motor keeps its own loss in l01_kif18a; the chain's is owned
here, and a chain in a motor is not counted again as a chain.

Default cell unchanged. The chain cohort rests at 0 U with an optional
supply, as the assembled pulse in l01_kif18a does, so no motor appears that
was not supplied, and a run using this route leaves that pulse at 0 so the
protein is not counted twice.

Suggested comparison, not run here: supply chains instead of assembled
motor at matched total KIF18A and follow motor supply, reserved plus ends,
CENP-E loss and the KIFBP-held fraction; then halve the cohort for the
square dependence.

Values. Measured: the two-subunit composition of the state. No
dimerization rate, chain abundance or chain half-life was found, and the
packet carries none for KIF18A. Borrowed: 0.25/(U T) pairing on the square
of the chain pool, the form and value l11_znt4 uses for its own homodimer,
an initial subunit depletion time of one T for a 2 U pulse, as in
l11_znt3_homodimer and l11_uso1_dimer; a 20 T chain lifetime, the KIF18B
free lifetime that l01_kif18a borrows for the motor, since no faster loss
for an unpaired kinesin chain was found and assuming one would be invention.
Assumed: irreversible pairing with no subunit exchange, as this cell
assumes for its other oligomers; no chaperone requirement for dimerization,
although KIFBP binds the assembled motor in l12_kifbp, which is a different
step; the dimer is the only competent form, which is what all three users
already assume by counting dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_kif18a import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorDimerization(Component):
    source = (
        "R-HSA-984631, two KIF18A per motor. Borrow the l11_znt4 homodimer "
        "form and rate, 0.25/(U T) on the square of the chain pool, an "
        "initial depletion time of one T for a 2 U pulse. Irreversible, "
        "with only the dimer competent, which is how l01_kif18a, "
        "l01_cenpe and l12_kifbp already count it."
    )
    subunits: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=pairing * subunits * subunits,
        per_cycle=[spend(2, subunits), form(1, dimer)],
        publish_extent=True,
    )


chain = cell.stock(cytosol, "free_kif18a_chain", U)
parts: tuple[Component, ...] = (
    MotorDimerization(subunits=chain, dimer=motor).named("l11_kif18a_dimerization"),
    synthesis(chain, 0 * U / T,
              source="Optional KIF18A chain cohort; leave the assembled mitotic pulse of "
                     "l01_kif18a at 0 when using this route, so the chain is not counted twice."),
    degradation(chain, 0.05 / T,
                source="Borrow the KIF18B 20 T free lifetime that l01_kif18a uses for the motor; "
                       "no separate measurement for an unpaired chain was found."),
)
start: dict[Stock, Quantity] = {chain: 0 * U}

parts = (*parts, *shared_draws(chain))
