"""Q7Z7A4. Compare GABA transporter sodium supply and ATP demand
at equal total surface pump early in a neural pulse. Include bound
pump in both protein balances and internalized ZNRF2 cargo in the
pump total. Keep three Na outward and two K inward per ATP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_nak as pump
from runs.contributions.l01_ska2 import SkaPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaInteraction(SkaPairing):
    source = (
        "PMC6725465 MONaKA binds beta1 and beta3. Assume accessible "
        "surface beta1 in the FXYD6 cohort and one prelocalized PXK "
        "per pump, 1/(U T) capture and 0.5/T release. Assume brief "
        "occupancy excludes internalization until dissociation. "
        "Use a fixed accessible PXK cohort without synthesis."
    )


class ModulatedPump(pump.SodiumPotassiumPump):
    source = (
        "PMC6725465 Fig 9A in vitro membrane ATPase activity reduced "
        "30–38% with MONaKA. Borrow 34% suppression for occupied "
        "human pump turnover as a scenario, independent of FXYD6. "
        "Keep parent ion and ATP scales. No inference of voltage."
    )


free = cell.stock(cytosol, "surface_accessible_pxk", U)
bound = cell.stock(cytosol, "pxk_atp1a1_atp1b1_fxyd6", U)
parts: tuple[Component, ...] = (
    BetaInteraction(first=pump.active, second=free, pair=bound),
    ModulatedPump(active=bound, na_i=pump.sodium_in, na_o=pump.sodium_out,
                   k_i=pump.potassium_in, k_o=pump.potassium_out, atp=pump.atp_c,
                   adp=pump.adp_c, pi=pump.phosphate_c, gain=1.5 * 0.66),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
