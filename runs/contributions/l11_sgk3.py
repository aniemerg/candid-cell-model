"""Compare optional SGK3 pulses in the epithelial ENaC scenario.

Follow surface sodium transfer and ULK1 tagging. Count internalized
channels as one each of alpha, beta and gamma and one spent ubiquitin
package. Include phosphorylated ligand-inaccessible NEDD4L in the
ligase balance. Omit reactivation during the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_enac import active as channel
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_nedd4l import ligase
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelRetention(Component):
    source = (
        "Q96BR1 RHEA:17989. PMC6824681 HEK293 phosphoproteomics "
        "supports SGK3 phosphorylation of NEDD4L. Extrapolate SGK "
        "control of NEDD4L–ENaC interaction (PMID 11696533) to SGK3. "
        "Assume one effective phosphate sequesters ligase at endosomes, "
        "also limiting access to ULK1 by compartmental separation. "
        "Unit-input kinase turnover 1/T. Borrow l09_nedd4l tagging "
        "scale, lump capture with uptake and share demands with basal "
        "loss above two pools/T. Buffer protons."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    ligase_access = share(free, capacity=limit * free, grant=proportional)
    channel_access = share(surface, capacity=limit * surface, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    tagging = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(rate=activity * kinase * free * atp,
                          per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    retrieve = cycle(rate=tagging * free * surface * package,
                     per_cycle=[move(1, surface, internal), spend(1, package)], publish_extent=True)


active = cell.stock(cytosol, "endosomal_active_sgk3", U)
marked = cell.stock(cytosol, "endosomal_phospho_nedd4l", U)
internal = cell.stock(cytosol, "internal_ubiquitylated_enac_abg", U)
route = ChannelRetention(kinase=active, free=ligase, marked=marked, surface=channel,
                         internal=internal, package=donor, atp=atp_c, adp=adp_c)
supply = synthesis(active, 0 * U / T, source="Optional PI3P-recruited kinase pulse.")
loss = degradation(active, 0.1 / T, source="Borrow ligase mean lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, internal: 0 * U}
