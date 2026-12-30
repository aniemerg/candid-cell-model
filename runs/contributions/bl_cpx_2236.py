'Human Complex Portal CPX-2236, complex-9606.tsv line 2118. STRIPAK complex, STRIP1-STRN3 variant. PPP2R1A P30153 x1, PPP2CA P67775 x1, STRN3 Q13033 x4, STRIP1 Q5VSL9 x1, MOB4 Q9Y3A3 x1, inositol hexakisphosphate CHEBI:17401 x1 bound on STRIP1, Mn2+ CHEBI:29035 x2 bound on PPP2CA. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33633399.'

# Four STRN3 chains assemble with one manganese-loaded PPP2R1A and PPP2CA pair, one IP6-bound
# STRIP1 and one MOB4. PMID 33633399, PDB 7K36 and EMD-22650 support the STRIP1 and STRN3
# assembly. Count two Mn ions and one IP6 throughout catalysis. Assume the unassembled
# cytosolic PP2Ac pulse represents C-alpha. Retain the local amount unit U, without
# transferring the concentration proxies of TMEM165 or IP6K2. Use the processed STRN3 cohort
# when applicable. The two MOB4 cohorts have identical binding assumptions and separate
# reversible returns.
# Only complete enzyme acts on STK3 (MST2) presented by SLMAP. Assume the preactivated input
# has one activation-loop phosphate in addition to the docking mark of l06_mob1a. Remove that
# one phosphate and recover SLMAP. The inactive product keeps any other marks. No regeneration
# of the kinase or ATP is inferred. Apply the same activity to either MOB4 form. No
# modification requirement is established.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for PPP2R1A,
# STRIP1. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_nta_mob4 import client as mob4_client
from runs.contributions.bl_nta_strn3 import client as striatin_client
from runs.contributions.l06_igbp1 import unassembled as c
from runs.contributions.l06_mob1a import active as mst2
from runs.contributions.l09_tmem165 import mn as mn
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip6 as ip6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2236, complex-9606.tsv line 2118. STRIPAK complex, STRIP1-STRN3 variant. PPP2R1A P30153 x1, PPP2CA P67775 x1, STRN3 Q13033 x4, STRIP1 Q5VSL9 x1, MOB4 Q9Y3A3 x1, inositol hexakisphosphate CHEBI:17401 x1 bound on STRIP1, Mn2+ CHEBI:29035 x2 bound on PPP2CA. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33633399. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class SymmetricContact(Component):
    source = "Two identical units per assembled pair. Count unordered encounters once."
    single: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class Inactivation(Component):
    source = 'Only complete enzyme acts on STK3 (MST2) presented by SLMAP. Assume the preactivated input has one activation-loop phosphate in addition to the docking mark of l06_mob1a. Remove that one phosphate and recover SLMAP. The inactive product keeps any other marks. No regeneration of the kinase or ATP is inferred. Apply the same activity to either MOB4 form. No modification requirement is established.'
    enzyme: Stock = reads_amount(U)
    dock: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * dock,
                   per_cycle=[spend(1, dock), form(1, released), form(1, product),
                              form(1, phosphate)], publish_extent=True)


mob4 = mob4_client.processed
a = cell.stock(cytosol, "free_ppp2r1a", U)
striatin = striatin_client.processed
strip = cell.stock(cytosol, "free_strip1", U)
apo = cell.stock(cytosol, "cpx_2236_apo", U)
one_mn = cell.stock(cytosol, "cpx_2236_one_mn", U)
metal = cell.stock(cytosol, "cpx_2236_metal", U)
dimer = cell.stock(cytosol, "cpx_2236_dimer", U)
tetramer = cell.stock(cytosol, "cpx_2236_tetramer", U)
platform = cell.stock(cytosol, "cpx_2236_platform", U)
loaded = cell.stock(cytosol, "cpx_2236_loaded", U)
vacant = cell.stock(cytosol, "cpx_2236_vacant", U)
complete = cell.stock(cytosol, "cpx_2236_complete", U)
plain_mob4 = mob4_client.plain
plain_complete = cell.stock(cytosol, "cpx_2236_plain_mob4", U)
slmap = cell.stock(cytosol, "free_slmap", U)
recognized = cell.stock(cytosol, "slmap_active_mst2", U)
inactive = cell.stock(cytosol, "mst2_after_stripak", U)
# Mathieson et al. 2018, doi:10.1038/s41467-018-03106-1, Data 2 row 4451, CC BY 4.0.
# Q14BN4. Whole-cell half-lives in non-dividing primary human hepatocytes in hours.
# Borrow their arithmetic mean for free SLMAP, assuming ten minutes per T.
slmap_loss = 0.69314718056 / (6 * ((76.333 + 55.076) / 2) * T)
parts: tuple[Component, ...] = (
    Access(pool=a).named("cpx_2236_a_access"),
    synthesis(a, 0.04 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(a, 0.04 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=strip).named("cpx_2236_strip_access"),
    synthesis(strip, 0.04 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(strip, 0.04 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=apo).named("cpx_2236_apo_access"),
    Contact(left=a, right=c, joined=apo).named("cpx_2236_apo_contact"),
    Access(pool=one_mn).named("cpx_2236_one_mn_access"),
    Contact(left=apo, right=mn, joined=one_mn).named("cpx_2236_one_mn_contact"),
    Access(pool=metal).named("cpx_2236_metal_access"),
    Contact(left=one_mn, right=mn, joined=metal).named("cpx_2236_metal_contact"),
    Access(pool=dimer).named("cpx_2236_dimer_access"),
    SymmetricContact(single=striatin, joined=dimer).named("cpx_2236_dimer_contact"),
    Access(pool=tetramer).named("cpx_2236_tetramer_access"),
    SymmetricContact(single=dimer, joined=tetramer).named("cpx_2236_tetramer_contact"),
    Access(pool=platform).named("cpx_2236_platform_access"),
    Contact(left=tetramer, right=metal, joined=platform).named("cpx_2236_platform_contact"),
    Access(pool=loaded).named("cpx_2236_loaded_access"),
    Contact(left=strip, right=ip6, joined=loaded).named("cpx_2236_loaded_contact"),
    Access(pool=vacant).named("cpx_2236_vacant_access"),
    Contact(left=platform, right=loaded, joined=vacant).named("cpx_2236_vacant_contact"),
    Contact(left=vacant, right=mob4, joined=complete,
            on_rate=0.25 / (U * T)).named("cpx_2236_complete_contact"),
    Access(pool=plain_complete).named("cpx_2236_plain_complete_access"),
    Contact(left=vacant, right=plain_mob4, joined=plain_complete,
            on_rate=0.25 / (U * T)).named("cpx_2236_plain_contact"),
    Access(pool=slmap).named("cpx_2236_slmap_access"),
    Access(pool=recognized).named("cpx_2236_recognized_access"),
    synthesis(slmap, slmap_loss * (0.3 * U),
              source="Assume effective adaptor supply balances free loss before binding."),
    degradation(slmap, slmap_loss, source="Q14BN4 free lifetime proxy in 1/T above."),
    degradation(inactive, 0.1 / T, source="Borrow l06_mob1a free active kinase lifetime."),
    Contact(left=slmap, right=mst2, joined=recognized,
            on_rate=0.4 / (U * T),
            off_rate=0.12 / T).named("cpx_2236_presentation"),
    Inactivation(enzyme=complete, dock=recognized, released=slmap, product=inactive,
                 phosphate=phosphate_c).named("cpx_2236_complete_turnover"),
    Inactivation(enzyme=plain_complete, dock=recognized, released=slmap, product=inactive,
                 phosphate=phosphate_c).named("cpx_2236_plain_complete_turnover"),
)
start: dict[Stock, Quantity] = {
    a: 1 * U,
    strip: 1 * U,
    apo: 0 * U,
    one_mn: 0 * U,
    metal: 0 * U,
    dimer: 0 * U,
    tetramer: 0 * U,
    platform: 0 * U,
    loaded: 0 * U,
    vacant: 0 * U,
    complete: 0 * U,
    plain_complete: 0 * U,
    slmap: 0.3 * U,
    recognized: 0 * U,
    inactive: 0 * U,
}
