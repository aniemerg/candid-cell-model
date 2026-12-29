"""Q9GZZ8 LACRT. Where does secreted lacritin sit once it is outside?

Measured, qualitative: recombinant lacritin binds collagen IV,
laminin-1, nidogen-1, fibronectin and vitronectin but not collagen I
or heparin (PMID 11419941, GO:0005518 IDA). Lacritin binds the SDC1
core N terminus only after heparanase has removed heparan sulfate,
and not SDC2 or SDC4 (PMID 16982797, HSG cells and pulldowns).
Message is confined to lacrimal and salivary gland among more than
50 tissues (PMID 11419941), so arrival here is a conditional input
at zero. No affinity or cell-surface rate was reported in abstract
units. All rate constants below are borrowed for an equal-rate
comparison and are replaceable.

Split free lacritin between the assembled alpha112 type IV node and
the heparanase-trimmed SDC1 core. Trimming moves SDC1 out of the
heparan-bearing surface cohort that collagen I, III and V, mobile
fibronectin, FGF2 and tail-dependent uptake draw on. Vary type IV
network or active HPSE at fixed lacritin and compare core occupancy
with free nodes left for integrin, type VII and laminin-332.

Count lacritin across free, node-held and core-held forms. Count
SDC1 across heparan-bearing, trimmed and lacritin-held forms, with
one chain equivalent released per trimmed receptor. Signalling and
the secretory response after core occupancy are not modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_network_iv import node
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l05_hpse import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoreExposure(Component):
    source = (
        "PMID 16982797: endogenous heparanase must partly or fully "
        "remove HS before lacritin binds SDC1. Borrow the 1/(U T) "
        "per-chain hazard of l05_hpse at unit active enzyme. Follow "
        "l02_sdc1 in counting one effective HS contact per receptor, "
        "so one cut exposes one core. Enzyme is read and retained. "
        "Water buffered. Regrowth of chains needs new SDC1 delivery."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=hydrolysis * enzyme * intact,
                 per_cycle=[move(1, intact, core), form(1, chains)], publish_extent=True)


class LacritinNodeHold(MatrixContact):
    source = (
        "PMID 11419941 collagen IV binding, site unmapped. Assume the "
        "one accessible patch per alpha112 node used by integrin, "
        "type VII and laminin-332 contacts, so a held node is "
        "unavailable to them. Borrow 1/(U T) encounter and 2 T "
        "residence. Laminin, nidogen, FN1 and VTN binding omitted."
    )


class LacritinCoreHold(MatrixContact):
    source = (
        "PMID 16982797 lacritin C-terminal domain on the trimmed SDC1 "
        "N terminus. One lacritin per core. Borrow the same encounter "
        "and residence as the node contact so partition follows "
        "abundance alone. Intact SDC1 is given no affinity."
    )


lacritin, held, core, occupied, chains = states = tuple(cell.stock(cytosol, key, U) for key in (
    "external_lacritin", "lacritin_iv112_node", "surface_sdc1_hs_trimmed",
    "sdc1_core_lacritin", "shed_sdc1_hs_chain_equivalents",
))
parts: tuple[Component, ...] = (
    Access(pool=lacritin).named("l02_lacritin_access"),
    CoreExposure(enzyme=active, intact=surface, core=core, chains=chains).named("l02_sdc1_core_exposure"),
    LacritinNodeHold(receptor=node, matrix=lacritin, bound=held).named("l02_lacritin_iv112_node"),
    LacritinCoreHold(receptor=core, matrix=lacritin, bound=occupied).named("l02_lacritin_sdc1_core"),
    synthesis(lacritin, 0 * U / T, source="Conditional tear or acinar lacritin arrival, off by default."),
    degradation(lacritin, 0.1 / T, source="Assume 10 T unbound lifetime, as for extracellular HPSE."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
