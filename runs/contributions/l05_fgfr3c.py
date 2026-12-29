"""P09038, PMID 10830168. Test whether FGFR3c recruitment
diverts retained FGF2 from FGFR1 at fixed heparan sulfate.
PMID 9271242 human FGFR3c competition favors FGF1. Restrict
to an FGF2 pulse with negligible FGF1. Assume weaker binding
than to FGFR1. Compare HPSE shedding and PLCG1 transfer by
each receptor at equal total receptor numbers.

PMIDs 9045692 and 26687682 motivate PLC signaling by receptor
pairs. Transfer the FGFR1 accounting to FGFR3c with one
activation-loop phosphate per chain and one PLC docking mark
per pair. Include two retained FGF2 and receptor chains in each
dimer and its PLC complex. Each PLC release after activation
costs one additional ATP. No heterodimers during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter
from runs.contributions import l05_fgfr1 as r
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FgfrThreeC(r.FgfrOne):
    source = (
        "Assume fourfold faster ligand escape than FGFR1 as a "
        "sensitivity comparison. Retain downstream encounter, "
        "PLC escape and transfer coefficients. No measured Kd."
    )
    ligand_off = parameter(2 / T, nonnegative=True)
    unbind = cycle(rate=ligand_off * r.FgfrOne.unit,
                   per_cycle=[move(1, r.FgfrOne.unit, r.FgfrOne.receptor), form(1, r.FgfrOne.ligand)])


surface, unit, pair, active, docked = states = tuple(
    cell.stock(cytosol, "fgfr3c_" + key, U) for key in (
        "surface", "hs_fgf2", "hs_fgf2_dimer", "activated_dimer", "plcg1",
    )
)
parts: tuple[Component, ...] = (
    FgfrThreeC(receptor=surface, ligand=r.retained, unit=unit, pair=pair, active=active, docked=docked,
               plc=r.free, marked=r.product, atp=r.atp_c, adp=r.adp_c),
    r.Access(pool=surface).named("fgfr3c_surface_access"),
    r.Access(pool=unit).named("fgfr3c_unit_access"),
    r.Access(pool=docked).named("fgfr3c_docked_access"),
    # PLCG1 docking here and CBL tagging in l09_cbl_fgfr3 both draw on the
    # activated dimer. One policy, here with its owner.
    r.Access(pool=active).named("fgfr3c_activated_dimer_access"),
    synthesis(surface, 0 * U / T, source="Optional mature FGFR3c delivery."),
    degradation(surface, 0.1 / T, source="Borrow FGFR1 free receptor residence of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
