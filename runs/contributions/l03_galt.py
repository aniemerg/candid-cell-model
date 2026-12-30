"""P07902 137719, 137723 and 137731 (cytosol). Human GALT crystal
structure PMC5081055 resolves covalent UMP and glucose 1-phosphate
at each subunit of the dimer. Count independently active sites. Keep
the uridyl group on enzyme until galactose 1-phosphate arrives.
UDP-glucose is also used by glycogen synthesis and ER donor import.
Cytosolic UDP-galactose remains distinct from luminal supplies.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_gale import galactose as udp_galactose
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeloirTransfer(Component):
    source = (
        "GALK1 UniProt P51570, assume rapid anomer equilibration and "
        "buffered Mg. P07902 GO:0008108. Assume forward pulse and 1 T "
        "encounters at unit pools. Hold the GALT site cohort stable to "
        "follow transient UMP commitment without losing bound nucleotide."
    )
    kinase: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    glucose_p: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # GALK1 P51570, human apparent Km 34 uM for ATP, PMID 12694189.
    # Assume 1000 micromolar per U for atp. Retain the original low-substrate slope.
    apparent_galk1_atp = parameter(0.034 * U, within=(1e-8, 100000))
    prime = cycle(rate=(phosphorylation * kinase * gal * atp)
                 * apparent_galk1_atp / (apparent_galk1_atp + atp),
                  per_cycle=[move(1, gal, acceptor), move(1, atp, adp)])
    load = cycle(rate=loading * free * donor,
                 per_cycle=[move(1, free, held), move(1, donor, glucose_p)], publish_extent=True)
    release = cycle(rate=delivery * held * acceptor,
                    per_cycle=[move(1, held, free), move(1, acceptor, product)], publish_extent=True)


galk = cell.stock(cytosol, "active_galk1", U)
gal1p = cell.stock(cytosol, "galactose_1_phosphate", U)
free = cell.stock(cytosol, "free_galt_sites", U)
held = cell.stock(cytosol, "ump_galt_sites", U)
route = LeloirTransfer(kinase=galk, gal=galactose, atp=atp_c, adp=adp_c, acceptor=gal1p,
                       free=free, held=held, donor=udp_glucose, glucose_p=g1p, product=udp_galactose)
# GALK1 forms a 2-chain enzyme. Mature GALK1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
galk1_assembly = homomer(
    "GALK1", cytosol, galk, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P51570 (GALK1), RHEA:13553. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(galk1_assembly.chain, 0.05 * U / T, source="Assume balanced cytosolic GALK1 supply.")
loss = degradation(galk, 0.05 / T, source="Borrow illustrative GUK1 lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
# Small starting cohort of vacant sites relative to a unit donor pulse.
start: dict[Stock, Quantity] = {galk: 1 * U, gal1p: 0 * U, free: 0.1 * U, held: 0 * U}


# GALK1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "GALK1", galk1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *galk1_assembly.parts)
start.update(galk1_assembly.start)
