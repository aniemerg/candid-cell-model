"""An optional capped subset of newly membrane-docked mother sites.

Reactome R-HSA-5626227, PMID 24982133 (CEP164 recruitment of TTBK2).
PMID 30375385 Fig 5 reports MPP9 phosphorylation at two serines by
TTBK2 and links MPP9 loss to CP110-CEP97 displacement. Resolve a
two-transfer branch without asserting both are obligatory. Assume one
latent CEP290 site becomes available to NPHP5 on uncapping. This
timing hypothesis does not require direct competition for a binding site.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_cep83 import docked
from runs.contributions.l11_nphp5 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
class SubdistalRecruitment(Component):
    source = (
        "Reactome R-HSA-5626699 and PMID 23400999 support MARK4:ODF2 "
        "association and a role in CP110 removal. Allow assembly before "
        "or after TTBK2 action. Model permissive occupancy during removal "
        "without assigning a MARK4 substrate. Assume one effective site "
        "per complex, 1 T capture at unit free kinase, 4 T residence, "
        "and 1 U half-effect. No turnover while bound."
    )
    kinase: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=association * kinase * sites,
                    per_cycle=[move(1, sites, occupied), spend(1, kinase)])
    release = cycle(rate=dissociation * occupied,
                    per_cycle=[move(1, occupied, sites), form(1, kinase)])


# Compare delayed uncapping at fixed docked supply across ODF2 totals.
# The sum of occupied and free subdistal sites remains constant.
mark4 = cell.stock(cytosol, "available_mark4", U)
odf2 = cell.stock(cytosol, "centriolar_odf2_sites", U)
occupied = cell.stock(cytosol, "centriolar_odf2_mark4", U)
recruitment = SubdistalRecruitment(kinase=mark4, sites=odf2, occupied=occupied)




class CapClearance(Component):
    source = (
        "Capped inputs are CP110:CEP97:MPP9 with latent CEP290. Assume "
        "rapid TTBK2 localization with a half-effect at 1 U docked sites. "
        "Docking is permissive and retained. Match shared ALK2 two-transfer "
        "completion scale at unit ATP and active kinase. Allow partner release "
        "over 1 T at saturating MARK4:ODF2, collecting phosphorylated fragments and released cap "
        "partners after proteasome processing."
    )
    dock: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    cp110: Stock = reads_amount(U)
    cep97: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    support: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    removal = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=activity * kinase * capped * atp * dock / (dock + 1 * U),
                   per_cycle=[move(1, capped, phospho), move(2, atp, adp)])
    uncap = cycle(rate=removal * marked * support / (support + half), publish_extent=True,
                  per_cycle=[move(1, marked, available), form(1, fragments),
                             form(1, cp110), form(1, cep97)])


kinase, capped, phospho, fragments, cp110, cep97 = (
    cell.stock(cytosol, name, U) for name in (
        "active_ttbk2", "cep290_mpp9_cp110_cep97", "cep290_bisphospho_mpp9_cp110_cep97",
        "bisphospho_mpp9_fragments", "free_cp110", "free_cep97",
    )
)
# PMID 30375385 Fig 6. Assume phosphorylation licenses K632 tagging.
# One charged donor package per MPP9 at 1 T unit encounter, identity
# of the active ligase unresolved. Ubiquitin recycling outside pulse.
# Only MPP9 is processed. Both clearance routes read marked as the
# disassembly-ready cap with its two-phosphate fragment equivalents
# pending release. Each intermediate retains one CEP290 and both
# partners. Compare NPHP5 entry across shared proteasome demands.
ligase, tagged, processing, marked = (cell.stock(cytosol, name, U) for name in (
    "mpp9_ligase_activity", "ubiquitinated_mpp9_cap", "proteasome_mpp9_cap",
    "cep290_cp110_cep97_processed_mpp9",
))
route = CapClearance(dock=docked, support=occupied, kinase=kinase, capped=capped, phospho=phospho, marked=marked,
                     available=sites, fragments=fragments, cp110=cp110, cep97=cep97,
                     atp=atp_c, adp=adp_c)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    recruitment,
    Tagging(ligase=ligase, donor=donor, client=phospho, tagged=tagged).named("tag_mpp9"),
    Delivery(extracted=tagged, available=free, occupied=processing).named("deliver_mpp9"),
    Process(bound=processing, free=free, products=marked).named("process_mpp9"),
    synthesis(ligase, 0.05 * U / T, source="Assume unit effective capacity at balance."),
    degradation(ligase, 0.05 / T, source="Borrow local TTBK2 lifetime."),
    synthesis(mark4, 0.05 * U / T, source="Assume supply balancing 1 U free MARK4."),
    degradation(mark4, 0.05 / T, source="Borrow TTBK2 lifetime for unbound MARK4."),
    synthesis(kinase, 0.05 * U / T, source="Assume effective supply maintaining 1 U."),
    degradation(kinase, 0.05 / T, source="Assume slow 20 T turnover during docking."),
    SharedDraw(pool=mark4).named("cytosol_available_mark4_shared_draw"),
    # Its own loss and the CEP78 sequestration of l12b_cep78 both claim this
    # effective ligase activity, which carried no allocation policy. Add the
    # one policy here, in the owner's file, with its own default draw.
    SharedDraw(pool=ligase).named("mpp9_ligase_activity_shared_draw"),
)
# Supply capped sites separately from already available CEP290. Compare
# NPHP5 binding and BBS2 entry. Each uncapping frees both partners once.
start: dict[Stock, Quantity] = {
    ligase: 1 * U, tagged: 0 * U, phospho: 0 * U, processing: 0 * U,
    mark4: 1 * U, odf2: 1 * U, occupied: 0 * U,
    kinase: 1 * U, capped: 0 * U, marked: 0 * U, fragments: 0 * U, cp110: 0 * U, cep97: 0 * U,
}
