'Human Complex Portal CPX-8606, complex-9606.tsv line 1406. STRIPAK complex, STRIP1-STRN4 variant. PPP2R1A P30153 x1, PPP2CA P67775 x1, STRIP1 Q5VSL9 x1, STRN4 Q9NRL3 x4, MOB4 Q9Y3A3 x1, inositol hexakisphosphate CHEBI:17401 x1 bound on STRIP1, Mn2+ CHEBI:29035 x2 bound on PPP2CA. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 33633399.'

# Four STRN4 chains assemble with one manganese-loaded PPP2R1A and PPP2CA pair, one IP6-bound
# STRIP1 and one MOB4. Infer composition and function by paralogy with CPX-2236, PMID 33633399.
# Count two Mn ions and one IP6 throughout catalysis. Assume the unassembled cytosolic PP2Ac
# pulse represents C-alpha. Retain the local amount unit U, without transferring the
# concentration proxies of TMEM165 or IP6K2. Use the processed STRN3 cohort when applicable.
# The two MOB4 cohorts have identical binding assumptions and separate reversible returns.
# Only complete enzyme acts on STK3 (MST2) presented by SLMAP. Assume the preactivated input
# has one activation-loop phosphate in addition to the docking mark of l06_mob1a. Remove that
# one phosphate and recover SLMAP. The inactive product keeps any other marks. No regeneration
# of the kinase or ATP is inferred. Apply the same activity to either MOB4 form. No
# modification requirement is established.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for STRN4. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_2236 import inactive, recognized, slmap
from runs.contributions.bl_cpx_2236 import loaded as loaded
from runs.contributions.bl_cpx_2236 import metal as metal
from runs.contributions.bl_nta_mob4 import client as mob4_client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-8606, complex-9606.tsv line 1406. STRIPAK complex, STRIP1-STRN4 variant. PPP2R1A P30153 x1, PPP2CA P67775 x1, STRIP1 Q5VSL9 x1, STRN4 Q9NRL3 x4, MOB4 Q9Y3A3 x1, inositol hexakisphosphate CHEBI:17401 x1 bound on STRIP1, Mn2+ CHEBI:29035 x2 bound on PPP2CA. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 33633399. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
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
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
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
    activity = parameter(0.4 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * dock,
                   per_cycle=[spend(1, dock), form(1, released), form(1, product),
                              form(1, phosphate)], publish_extent=True)


mob4 = mob4_client.processed
striatin = cell.stock(cytosol, "free_strn4", U)
dimer = cell.stock(cytosol, "cpx_8606_dimer", U)
tetramer = cell.stock(cytosol, "cpx_8606_tetramer", U)
platform = cell.stock(cytosol, "cpx_8606_platform", U)
vacant = cell.stock(cytosol, "cpx_8606_vacant", U)
complete = cell.stock(cytosol, "cpx_8606_complete", U)
plain_mob4 = mob4_client.plain
plain_complete = cell.stock(cytosol, "cpx_8606_plain_mob4", U)
parts: tuple[Component, ...] = (
    Access(pool=striatin).named("cpx_8606_striatin_access"),
    synthesis(striatin, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(striatin, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=dimer).named("cpx_8606_dimer_access"),
    SymmetricContact(single=striatin, joined=dimer).named("cpx_8606_dimer_contact"),
    Access(pool=tetramer).named("cpx_8606_tetramer_access"),
    SymmetricContact(single=dimer, joined=tetramer).named("cpx_8606_tetramer_contact"),
    Access(pool=platform).named("cpx_8606_platform_access"),
    Contact(left=tetramer, right=metal, joined=platform).named("cpx_8606_platform_contact"),
    Access(pool=vacant).named("cpx_8606_vacant_access"),
    Contact(left=platform, right=loaded, joined=vacant).named("cpx_8606_vacant_contact"),
    Contact(left=vacant, right=mob4, joined=complete,
            on_rate=0.3 / (U * T)).named("cpx_8606_complete_contact"),
    Access(pool=plain_complete).named("cpx_8606_plain_complete_access"),
    Contact(left=vacant, right=plain_mob4, joined=plain_complete,
            on_rate=0.3 / (U * T)).named("cpx_8606_plain_contact"),
    Inactivation(enzyme=complete, dock=recognized, released=slmap, product=inactive,
                 phosphate=phosphate_c).named("cpx_8606_complete_turnover"),
    Inactivation(enzyme=plain_complete, dock=recognized, released=slmap, product=inactive,
                 phosphate=phosphate_c).named("cpx_8606_plain_complete_turnover"),
)
start: dict[Stock, Quantity] = {
    striatin: 1 * U,
    dimer: 0 * U,
    tetramer: 0 * U,
    platform: 0 * U,
    vacant: 0 * U,
    complete: 0 * U,
    plain_complete: 0 * U,
}
