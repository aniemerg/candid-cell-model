"""Q13402, PMID 17352418. Transfer mouse retinal pigment epithelial
MYRIP and MYO7A association with RAB27A-positive melanosomes.
Use delivered pigment as an organelle tracer in this context with
melanocyte MLPH and Rab36 return omitted. Vary motor and follow free
RAB27A and apical cargo. Each engaged or moving unit holds one MYRIP
and RAB27A-GTP. Only moving holds motor. Count apical in cargo totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_mlph as pigment
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalCapture(pigment.PigmentCapture):
    source = (
        "Borrow MLPH ordered adaptor and motor capture at 1/T "
        "for unit partners, 2 T escape and one effective ATP "
        "hydrolysis for local delivery to cortical actin. Assume "
        "a separate apical tether permits immediate motor reuse."
    )


class ApicalReturn(Component):
    source = "Assume passive redistribution after a mean 4 T apical residence."
    retained: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    off = parameter(0.25 / T, nonnegative=True)
    leave = flow(source=retained, target=mobile, rate=off * retained, publish_total=True)


motor = cell.stock(cytosol, "available_myo7a", U)
adaptor = cell.stock(cytosol, "available_myrip", U)
engaged, moving, apical = tuple(
    cell.stock(pigment.melanosome, name, U) for name in
    ("cargo_rab27a_myrip", "myo7a_myrip_cargo", "apical_rpe_pigment_cargo")
)
parts: tuple[Component, ...] = (
    ApicalCapture(cargo=pigment.delivered, rab=pigment.rab, adaptor=adaptor, engaged=engaged,
                  motor=motor, moving=moving, tracks=pigment.filament, peripheral=apical,
                  atp=pigment.atp_c, adp=pigment.adp_c, pi=pigment.phosphate_c).named("myo7a_apicalcapture"),
    ApicalReturn(retained=apical, mobile=pigment.delivered),
    Access(pool=pigment.delivered).named("pigment_adaptor_access"),
    Access(pool=pigment.rab).named("pigment_rab27a_access"),
    Access(pool=motor).named("rpe_myo7a_access"),
    synthesis(motor, 0 * U / T, source="Conditional retinal motor supply with stable MYRIP pulse."),
    degradation(motor, 0.05 / T, source="Illustrative free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, adaptor, engaged, moving, apical)}
