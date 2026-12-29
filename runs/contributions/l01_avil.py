"""PMID 29058690 human podocytes. AVIL supports F-actin bundling,
PLCE1 recruitment and EGF-dependent DAG formation. Compare DAG
kinase demand and ACTB available for branching across AVIL inputs.
Each bridge retains two existing ACTB equivalents. One PI(4,5)P2
produces one DAG and one IP3 with water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ipp import AdhesionBridges, filament
from runs.contributions.l05_bdkrb2 import pip2, dag, ip3
from runs.contributions.l12_spry2 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdvillinBundles(AdhesionBridges):
    source = (
        "Hold calcium permissive for bundling. Borrow IPP two-contact "
        "capture 0.6/(U² T) and 4 T residence. Omit severing."
    )


class CorticalPlc(Component):
    source = (
        "Assume fast PLCE1 recruitment to AVIL-rich cortex and "
        "activation downstream of accessible phospho-EGFR with 1 U "
        "midpoints. Use bundle amount as a local proxy. Assume 1/T "
        "PIP2 turnover at 1 U fully recruited enzyme."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _local = enzyme * bundle / (1 * U + bundle) * signal / (1 * U + signal)
    split = cycle(rate=activity * _local * substrate,
                  per_cycle=[move(1, substrate, lipid), form(1, soluble)], publish_extent=True)


free = cell.stock(cytosol, "available_advillin", U)
bound = cell.stock(cytosol, "advillin_actb_pair", U)
enzyme = cell.stock(cytosol, "competent_plce1", U)
parts: tuple[Component, ...] = (
    AdvillinBundles(mobile=free, polymer=filament, bridges=bound),
    CorticalPlc(enzyme=enzyme, signal=receptor, bundle=bound, substrate=pip2, lipid=dag, soluble=ip3),
    synthesis(enzyme, 0 * U / T, source="Optional podocyte PLCE1 supply."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T enzyme lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, enzyme: 0 * U}
