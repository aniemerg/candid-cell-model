"""P4HA3 recruits P4HB to form collagen prolyl hydroxylase III.

Q7Z4N8, RHEA:18945, PMID 14500733. An ER type III alpha homopair
uses two P4HB subunits. Reuse the alpha-beta assembly pathway in
l02_p4h_assembly. As there, either free P4HB redox form can bind
and no mixed alpha pairs are formed. Count one PDI per intermediate,
two per mature complex. This competes with type I and II assembly
and free PDI use in folding. A conditional P4HA3 alpha input is the
only supply. Whole-complex loss retires both subunit types together.

Keep the accessible collagen cohort separate from type I substrate.
Neither the collagen type nor its delivery is established here.
The connection to type I processing is through PDI and cosubstrates.
One turnover marks one proline in place. Share rapidly accessible
small metabolites across the ER boundary as in l02_p4ha2. Use a
separate apparent 2-oxoglutarate Km of 20 micromolar for P4HA3.
Assume 22 micromolar/U, placing the 22 micromolar P4HA2 value at
its 1 U reference. Retain the mapped P4HA3 midpoint.
The reported 0.5 micromolar ferrous iron Km is a cofactor observation.
Assume buffered available iron, ascorbate support and no uncoupling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ero1b import oxidized, reduced
from runs.contributions.l02_p4h_assembly import HydroxylaseAssembly
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenProlineHydroxylation(Component):
    source = (
        "Q7Z4N8, PMID 14500733. Assumed independent 1 U oxygen "
        "and prolyl-site midpoints. Rate per tetramer in 1/T absorbs "
        "both catalytic subunits. Retain the tetramer on turnover."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    donor_half = parameter((20 / 22) * U, within=(0.001, 1000))
    site_half = parameter(1 * U, within=(0.001, 1000))
    oxygen_half = parameter(1 * U, within=(0.001, 1000))
    modify = cycle(
        rate=(turnover * enzyme * donor / (donor_half + donor)
              * site / (site_half + site) * oxygen / (oxygen_half + oxygen)),
        per_cycle=[move(1, site, modified), move(1, donor, succinate),
                   spend(1, oxygen), form(1, carbon)],
        publish_extent=True,
    )


alpha = cell.stock(cytosol, "er_free_p4ha3", U)
pair = cell.stock(cytosol, "er_p4ha3_p4hb_pair", U)
tetramer = cell.stock(cytosol, "er_active_p4ha3_p4hb_tetramer", U)
proline = cell.stock(cytosol, "er_type_iii_hydroxylase_collagen_proline", U)
product = cell.stock(cytosol, "er_type_iii_hydroxylase_collagen_hydroxyproline", U)
parts: tuple[Component, ...] = (
    HydroxylaseAssembly(
        alpha=alpha, red=reduced, ox=oxidized, pair=pair, active=tetramer,
    ).named("met_p4ha3_assembly"),
    CollagenProlineHydroxylation(
        enzyme=tetramer, site=proline, modified=product, donor=keto,
        oxygen=oxygen, succinate=succinate, carbon=gas,
    ).named("met_p4ha3_hydroxylation"),
    synthesis(alpha, 0 * U / T, source="Conditional ER delivery without replenishment."),
    degradation(alpha, 0.5 / T, source="Borrow free alpha chain loss from P4HA1 assembly."),
    degradation(tetramer, 0.05 / T, source="Assume 20 T mean residence for the intact complex."),
)
start: dict[Stock, Quantity] = {
    alpha: 0 * U, pair: 0 * U, tetramer: 0 * U,
    proline: 0 * U, product: 0 * U,
}
