"""R-HSA-9911580. RORβ and RORγ1 activation compete with RORA and REV-ERBα.

PMID 21628546 supports positive NRIP1 action with RORA. Borrow the
same PGC-1α/NRIP1 set and p300 requirement for β and γ1 as suggested
by Reactome. Assume receptor-first binding for these two isoforms and
one matched cofactor set per ARNTL promoter. No extra histone writing.
Supply RORβ only in a competent tissue context.

Without cofactors, occupancy alone can exclude productive RORA. With
them the same promoters contribute to existing BMAL1 translation.
Count one receptor per footprint, one cofactor set in primed and active,
and one EP300 in active. NCOR1 recruitment by REV-ERBα requires release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_rorc as gamma, transcription as tx
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebf1 import cofactors
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BetaBinding(bm.ROREBinding):
    source = "R-HSA-9911580. Borrow RORA accessible-site binding and release."


class RorPartner(BAF45Binding):
    source = "Assume the RORA scales 1/(U T) association and 0.5/T dissociation for both partners."


rorb = cell.stock(nucleus, "free_ror_beta", U)
bound = cell.stock(nucleus, "arntl_ror_beta", U)
start: dict[Stock, Quantity] = {rorb: 0 * U, bound: 0 * U}


def recruit(name: str, site: Stock) -> tuple[Component, ...]:
    primed = cell.stock(nucleus, name + "_pgc1a_nrip1", U)
    active = cell.stock(nucleus, name + "_pgc1a_nrip1_p300", U)
    start.update({primed: 0 * U, active: 0 * U})
    return (
        RemodelerAccess(pool=site).named(name + "_access"),
        RorPartner(scaffold=site, partner=cofactors, assembled=primed).named(name + "_cofactors"),
        RemodelerAccess(pool=primed).named(name + "_primed_access"),
        RorPartner(scaffold=primed, partner=p300, assembled=active).named(name + "_p300"),
        bm.ArntlOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=active, message=bm.message).named(name + "_output"),
    )


parts: tuple[Component, ...] = (
    synthesis(rorb, 0 * U / T, source="Optional RORB context, no default production."),
    degradation(rorb, 0.25 / T, source="Borrow RORA 4 T lifetime."),
    RemodelerAccess(pool=rorb).named("ror_beta_access"),
    BetaBinding(free=rorb, vacant=bm.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=cofactors).named("pgc1a_nrip1_access"),
    *recruit("arntl_rorb", bound), *recruit("arntl_rorc", gamma.bound),
)
