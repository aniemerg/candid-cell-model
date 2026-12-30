"""CPX-26463, PMID 29301961. Human C spliceosomes position
CWC25 and YJU2 alongside DHX38. Represent the supplied competent
cohort as carrying the remaining matched spliceosome inventory,
including CDC40 reserved upstream. Count one of each explicit factor
per branched complex. Collapse branching and rapid DHX38 docking.
Return the two first-step factors at remodeling, ignoring finer
differences in departure times. CDC40 continues to DHX8 recovery.

Resolve half the opportunities illustratively. Replace both sides
of the old event bridge with direct transfers so shared limits apply
equally to losses and arrivals. Only the unresolved
fraction still goes through the old branched stock. Compare 0.1
and 1 U CWC25 for major pre-C* entry and shared helicase available
to minor splicing. Include complete in each factor total and in
the CDC40-bearing stage balance. Debit one ATP only on remodeling.

PMID 33220177. PPIL1 contacts PRP17 (CDC40). Represent its
structural contribution on the resolved C cohort, without requiring
proline isomerization. Assume one PPIL1 per CDC40-bearing complex
during this interval only and rapid exchange outside it. Compare
limiting PPIL1 for legacy branching versus DHX38 reservation. Count
one PPIL1 per complete particle in addition to free protein.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs import expression_sources
from runs.contributions import l04_priming as upstream, l12_dhx38 as downstream
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MajorCAssembly(Component):
    source = "Match 1 T per step at unit inputs. Assume effective coincident factor capture."
    legacy: Stock = reads_amount(U)
    outgoing: Flow = reads_flow(U / T)
    incoming: Flow = reads_flow(U / T)
    competent: Stock = reads_amount(U)
    cwc25: Stock = reads_amount(U)
    yju2: Stock = reads_amount(U)
    # PMID 11991638 and DOI 10.1038/s44318-024-00052-1.
    # Track the RBM22 complement stabilizing the catalytic RNA in
    # the resolved cohort. Earlier marker stages buffer this protein.
    # Count occupancy from branching to PRP16 remodeling as a proxy,
    # without assigning direct binary binding to PPIL1. At limiting
    # RBM22 compare free PPIL1 and the fraction using legacy states.
    rbm22: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    remodeled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    resolved = parameter(0.5, within=(0, 1))
    transfer = parameter(1 / (U * T), nonnegative=True)
    reduce_exit = control(target=outgoing, replace=0 * outgoing.baseline)
    reduce_entry = control(target=incoming, replace=0 * incoming.baseline)
    unresolved = cycle(rate=(1 - resolved) * upstream.priming.branching * competent,
                       per_cycle=[move(1, competent, legacy)], publish_extent=True)
    branch = cycle(
        rate=resolved * upstream.priming.branching * competent * cwc25 * yju2 * helicase * scaffold
             * rbm22 / (1 * U * U * U * U * U),
        per_cycle=[move(1, competent, complete), spend(1, cwc25), spend(1, yju2), spend(1, helicase), spend(1, scaffold),
                   spend(1, rbm22)],
        publish_extent=True,
    )
    remodel = cycle(
        rate=transfer * complete * atp,
        per_cycle=[move(1, complete, remodeled), form(1, cwc25), form(1, yju2), form(1, helicase), form(1, scaffold),
                   form(1, rbm22), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )



rbm22 = cell.stock(nucleus, "available_rbm22", U)
ppil1 = cell.stock(nucleus, "available_ppil1", U)
cwc25 = cell.stock(nucleus, "free_cwc25", U)
yju2 = cell.stock(nucleus, "free_yju2", U)
complete = cell.stock(nucleus, "major_c_cwc25_yju2_dhx38", U)
route = MajorCAssembly(rbm22=rbm22, legacy=downstream.branched, outgoing=upstream.priming.first_step, incoming=downstream.processing.enter,
                       competent=upstream.competent, scaffold=ppil1, cwc25=cwc25, yju2=yju2, helicase=downstream.dhx38,
                       complete=complete, remodeled=downstream.first, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (Access(pool=upstream.competent).named("major_branch_access"), route)
start: dict[Stock, Quantity] = {rbm22: 1 * U, ppil1: 1 * U, cwc25: 1 * U, yju2: 1 * U, complete: 0 * U}
parts += (
    Access(pool=rbm22).named("major_rbm22_access"),
    synthesis(rbm22, 0.1 * U / T, source="Match PPIL1 supply at unit free reference."),
    degradation(rbm22, 0.1 / T, source="Borrow PPIL1 free lifetime of 10 T."),
    Access(pool=ppil1).named("major_ppil1_access"),
    synthesis(ppil1, 0.1 * U / T, source="Assume turnover balanced at unit free PPIL1."),
    degradation(ppil1, 0.1 / T, source="Borrow 10 T free lifetime of AQR."),
)


# PPIL1 (UniProt Q9Y3C6, GO:0003755) supplies the nucleus pool read by MajorCAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PPIL1", ppil1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# RBM22 (UniProt Q9NW64, GO:0071007) supplies the nucleus pool read by MajorCAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_rbm22 = expression_sources.replace_supply(
    parts, "RBM22", rbm22, route="nuclear", existing_message=True,
)
parts = expression_birth_rbm22.parts
start.update(expression_birth_rbm22.start)
