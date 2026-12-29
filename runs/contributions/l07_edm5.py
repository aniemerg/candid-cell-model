"""MCIDAS can use E2F5-DP1 for the shared DEUP1 promoter.

R-HSA-9960756, PMID 24934224 (Xenopus multicilin complexes).
Use E2F5 as an alternative to E2F4 in the mammalian DEUP1 response,
an extrapolation. Each assembled or inhibited unit holds two MCIDAS
chains and one E2F5-DP1 pair. Geminin competes before promoter entry.

Extra E2F5 can relieve dependence on E2F4, but E2F5 captured here
is unavailable for the GMNC-TAp73 loop. Both forms compete for the
same DEUP1 promoter and supply only its existing transcript.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l12_mcidas as m, transcription as tx
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc import GemininInhibition, gmnn
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tap73 import pair
from runs.contributions import l07_tap73 as feedback
from runs.nuclear_inventory import cell, nucleus


class Edm5Assembly(BAF45Binding):
    source = "R-HSA-9960756. Assume E2F4-like 1/(U T) association and 2 T residence."


assembled = cell.stock(nucleus, "mcidas_e2f5_dp1", U)
masked = cell.stock(nucleus, "gmnn_mcidas_e2f5_dp1", U)
bound = cell.stock(nucleus, "deup1_promoter_mcidas_e2f5", U)
parts: tuple[Component, ...] = (
    Edm5Assembly(scaffold=pair, partner=m.factor, assembled=assembled),
    GemininInhibition(scaffold=assembled, partner=gmnn, assembled=masked).named("gmnn_edm5"),
    m.DeupBinding(free=assembled, vacant=m.vacant, bound=bound, opened=ac.opened,
                  closed=ac.closed).named("edm5_deup1_binding"),
    m.DeupOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=m.message).named("edm5_deup1_output"),
    *(RemodelerAccess(pool=s).named("edm5_access_" + s.key.replace(".", "_"))
      for s in (pair, m.factor, assembled, gmnn, m.vacant)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (assembled, masked, bound)}

# R-HSA-9960764. Select the E2F5 option at the same TP73 site.
# PMID 27257214 supports the multicilin input. Borrow E2F4 kinetics
# without assuming measured equivalence. Every occupied site here
# sequesters one EDM5 away from DEUP1 or geminin. All three promoter
# inputs use the same translation, assembly and feedback mechanisms.
p73_bound = cell.stock(nucleus, "tap73_promoter_mcidas_e2f5_dp1", U)
start[p73_bound] = 0 * U
parts += (
    feedback.AirwayDock(free=assembled, vacant=feedback.site, bound=p73_bound,
                        opened=ac.opened, closed=ac.closed).named("edm5_tap73_binding"),
    feedback.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                          available=p73_bound, message=feedback.message).named("edm5_tap73_output"),
)
