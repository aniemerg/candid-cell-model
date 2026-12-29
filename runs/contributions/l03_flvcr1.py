"""RE-9661408. FLVCR1-2 carries new heme out to the cytosol.

Reactome R-HSA-9661408 in heme biosynthesis has FLVCR1-2, the
mitochondrial isoform of the heme transporter, carry heme from the
matrix to the cytosol, citing PMID 23187127; the event was read from
the queue record and the paper was not.

l03_fech makes heme b in the matrix and sends it to the
HCCS-accessible intermembrane space pool of l03_cyc1, for cytochrome c1
and the other c-type cytochromes. That was its only fate: the cytosolic
heme of l03_gower, which the globin assembly there, the heme-regulated
kinase of l01_hri, the ALAS1 promoter feedback of l03_alas1_promoter
and PTGES2 all read, had no mitochondrial source.

Here a carrier cohort moves matrix heme b to that cytosolic pool, and
the two fates compete for the same new heme.

So another component sees the whole heme feedback close. New heme that
leaves the matrix raises the cytosolic pool, which quietens HRI and so
lowers eIF2 phosphorylation, feeds back on ALAS1 expression and
supplies globin assembly, while heme kept inside goes to the c-type
cytochromes instead. Export therefore competes with respiratory
cytochrome maturation for the product of ferrochelatase, which itself
depends on iron, protoporphyrin IX and the holofrataxin route of
l03_fech_frataxin.

The carrier is counted as functional transport equivalents after
insertion, with no import route, no cost and no reverse flux: net
export only. Protoporphyrin IX starts empty in l03_fech, so the default
cell is unchanged. One heme leaves the matrix per heme delivered.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_fech import product as inside
from runs.contributions.l03_gower import heme as outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeExport(Component):
    source = (
        "Reactome R-HSA-9661408 for the transport and its direction; no "
        "rate is given there. Assumed 1/(U T) at unit carrier and unit "
        "matrix heme, the delivery scale l03_fech uses for the "
        "intermembrane route, so export and cytochrome supply are "
        "comparable at unit amounts. The carrier is read and retained, "
        "with no nucleotide or gradient cost and no reverse flux."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    export = cycle(rate=activity * carrier * inside,
                   per_cycle=[move(1, inside, outside)], publish_extent=True)


active = cell.stock(matrix, "inner_membrane_flvcr1_2", U)
parts: tuple[Component, ...] = (
    HemeExport(carrier=active, inside=inside, outside=outside).named("l03b_flvcr1_2_heme_export"),
    Access(pool=active).named("l03b_flvcr1_2_access"),
    synthesis(active, 0.05 * U / T, source="Assume insertion balancing loss at one unit of carrier."),
    degradation(active, 0.05 / T, source="Borrow the 20 T carrier lifetime used for the other inner membrane transporters here."),
)
# Matrix heme b and cytosolic heme keep their owners' policies in
# l03_fech and l03_gower. Illustrative: run protoporphyrin IX into FECH
# and compare cytochrome c1 maturation with cytosolic heme, HRI activity
# and globin assembly as the carrier varies.
start: dict[Stock, Quantity] = {active: 1 * U}
