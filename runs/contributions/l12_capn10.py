"""PMC6233169 Fig 2. CAPN10 processes MAP1B into associated
heavy and light chains. Processed material shows stronger microtubule
co-sedimentation. Resolve a lattice-directed branch from free newly
translated MAP1B. The parallel EB1/3 branch retains its implicit rapid
processing convention. Assume effective exclusion of soluble EB
sequestration once committed to this branch, without assigning an
EB-binding defect to cleavage.

Vary active CAPN10 and compare EB availability for CLIP-170 and
accessible polymer for transport. Count free product, soluble EB
complexes, mature and attached toward translation. Each attached unit
holds one polymer contact and one heavy/light pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_cap import product
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MapProcessing(Component):
    source = (
        "Assume 1 T processing at unit active protease, matching "
        "EB encounter. Buffer water. Active enzyme input absorbs "
        "activation state without an assumed calcium threshold."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    cut = parameter(1 / (U * T), nonnegative=True)
    cleave = flow(source=precursor, target=mature, rate=cut * enzyme * precursor, publish_total=True)


class MapContact(BAF45Binding):
    source = "Assume only mature contact resolved, 1/(U T) capture and 2 T residence as for soluble EB."


enzyme = cell.stock(cytosol, "active_capn10", U)
mature = cell.stock(cytosol, "capn10_map1b_hc_lc", U)
attached = cell.stock(cytosol, "polymer_map1b_hc_lc", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic active protease supply."),
    degradation(enzyme, 0.05 / T, source="Assumed mean active lifetime 20 T."),
    MapProcessing(enzyme=enzyme, precursor=product, mature=mature),
    MapContact(scaffold=polymer, partner=mature, assembled=attached),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, mature: 0 * U, attached: 0 * U}
