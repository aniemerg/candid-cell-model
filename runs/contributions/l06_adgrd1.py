"""Q6QNK2 ADGRD1 (GPR133). Androgen occupancy recruits shared Gs.

PMID 39884271 (Yang et al. 2025, Cell 188:1589): 5-alpha-DHT activates
GPR133 in muscle cells, raising cAMP, with cryo-EM of the steroid-bound
GPR133-Gs complex. PMID 22025619 (Bohnekamp and Schoneberg 2011,
transfected cells): the receptor couples to Gs and raises cAMP without
an added ligand.

Use the existing free DHT of l05_dhrs9 and the Gs heterotrimer, active
alpha, beta-gamma and guanine nucleotides of l12_adrb2. One receptor
holds one DHT. The occupied receptor takes one heterotrimer into a
nucleotide-free complex, and GTP loading returns the occupied receptor
with active alpha and beta-gamma, as in l12_gpr52. Hydrolysis,
reassembly and cyclase output stay with their owners.

Two things are withheld from second steps: DHT on the receptor is out of
reach of DHRS9 and AKR1C3 reduction, and Gs in either complex is out of
reach of the other Gs-coupled receptors. Compare cAMP, free DHT decay and
beta-adrenergic exchange at matched DHT with and without a receptor
pulse. No receptor by default, since expression is tissue restricted.
The androgen receptor and autoproteolytic receptor fragments are not
modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dhrs9 import dht
from runs.contributions.l12_gpr52 import SelfActivation, active, gdp, gtp, partner, trimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AndrogenOccupancy(Component):
    source = (
        "PMID 39884271, one steroid per receptor in the structure. No "
        "affinity or EC50 is transcribed. Assumed: 5/(U T) association and "
        "0.1/T release, a 0.02 U midpoint placed below the 0.12 U DHT Km "
        "carried by l05_dhrs9 so that the receptor responds before the "
        "enzyme saturates. The membrane-permeant steroid is taken to "
        "equilibrate fast, so cytosolic free DHT stands for the level at "
        "the receptor."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(5 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, bound)], publish_extent=True)
    release = cycle(rate=dissociation * bound,
                    per_cycle=[form(1, ligand), move(1, bound, receptor)])


class AndrogenCoupling(SelfActivation):
    source = (
        "PMID 39884271 GPR133-Gs complex. Borrow the GPR52 encounter and "
        "nucleotide loading of 2/(U T). The complex keeps receptor, DHT, "
        "alpha and beta-gamma. Loading returns the DHT-occupied receptor."
    )


class BasalCoupling(SelfActivation):
    source = (
        "PMID 22025619 ligand-independent cAMP rise on expression. The "
        "ratio of basal to androgen-driven coupling is not measured here. "
        "Assumed one tenth of the occupied encounter, 0.2/(U T)."
    )


free = cell.stock(cytosol, "surface_adgrd1", U)
occupied = cell.stock(cytosol, "dht_adgrd1_surface", U)
engaged = cell.stock(cytosol, "dht_adgrd1_nucleotide_free_gs", U)
idle = cell.stock(cytosol, "adgrd1_nucleotide_free_gs", U)
# Each coupling instance publishes the one policy for its receptor state.
parts: tuple[Component, ...] = (
    AndrogenOccupancy(ligand=dht, receptor=free, bound=occupied).named("adgrd1_dht_binding"),
    AndrogenCoupling(receptor=occupied, gs=trimer, bound=engaged, alpha=active,
                     pair=partner, donor=gtp, released=gdp).named("adgrd1_dht_coupling"),
    BasalCoupling(receptor=free, gs=trimer, bound=idle, alpha=active, pair=partner,
                  donor=gtp, released=gdp, bind=0.2 / (U * T)).named("adgrd1_basal_coupling"),
    synthesis(free, 0 * U / T, source="Optional mature surface delivery, for example muscle."),
    degradation(free, 0.05 / T, source="Borrow the 20 T free surface lifetime used for GPR52."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, occupied, engaged, idle)}
