"""RE-6797957. Betaine made in the matrix reaches the cytosol.

Reactome R-HSA-6797957, in choline catabolism: SLC22A4 transports
betaine from the mitochondrial matrix to the cytosol. The event
references PMIDs 33124720, 10966938 and 16729965; none was read for a
rate here, and the carrier identity is taken from the event.

l03_chdh oxidizes choline to betaine aldehyde and l03_betaine finishes
it to matrix betaine with ALDH7A1, where it stopped: nothing read the
matrix pool. BHMT in l10_bhmt uses cytosolic betaine as the methyl
donor that remethylates homocysteine to methionine, and that pool had
no mitochondrial source. The two were separate halves of one route.

Here the carrier moves betaine out. Another component sees choline
oxidation feed the methionine cycle: matrix betaine now reaches BHMT,
which supplies methionine for SAM and so for every matrix and nuclear
methyltransferase that draws on it, and the homocysteine it consumes
comes back from that cycle. Matrix betaine no longer accumulates, so
ALDH7A1 keeps working on betaine aldehyde and CHDH keeps delivering
ubiquinol to complex III.

Limits. The direction is taken from the event and written as a
one-way carrier, since the event gives no reverse step; whether
SLC22A4 also returns betaine or couples the move to another ion is
unresolved here, so no counter-substrate is debited and no drive is
spent. The rate is assumed. Matrix betaine starts empty in
l03_betaine, so the default cell is unchanged until choline is
supplied. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_betaine import betaine as inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_bhmt import donor as outside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaineExport(Component):
    source = (
        "R-HSA-6797957 for the carrier and its direction; no rate is "
        "taken from the event. Assume 1/(U T), the dilute carrier scale "
        "this cell uses for matrix solute exchange, so a unit carrier "
        "empties a unit pool in about one T. Equal effective volumes on "
        "both sides, as for the other matrix carriers."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transport = parameter(1 / (U * T), nonnegative=True)
    export = flow(source=inside, target=outside,
                  rate=transport * carrier * inside, publish_total=True)


active = cell.stock(matrix, "inner_membrane_slc22a4", U)
parts: tuple[Component, ...] = (
    BetaineExport(carrier=active, inside=inside, outside=outside).named("l03_slc22a4_betaine_export"),
    Access(pool=active).named("l03_slc22a4_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced insertion at 1 U competent carrier."),
    degradation(active, 0.05 / T, source="Borrow the 20 T inner membrane carrier lifetime of l03_slc25a20."),
)
# Cytosolic betaine keeps its policy in l10_bhmt and matrix betaine is
# drawn only by this export. Illustrative: supply choline and compare
# methionine from BHMT with the matrix betaine left behind.
start: dict[Stock, Quantity] = {active: 1 * U}
