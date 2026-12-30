'Human Complex Portal CPX-592, complex-9606.tsv line 193. Cytoplasmic exosome complex, DIS3L variant. EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, DIS3L Q8TF46 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on DIS3L. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 17174896, 26726035, 23352926, 24525139.'

# Assemble an EXOSC1-9 core using the same free EXOSC1 and the processed EXOSC3, EXOSC7 and
# EXOSC8 cohorts. No requirement for these modifications is inferred. PDB 2NN6 motivates the
# PH-like ring and three cap chains. The grouping is bookkeeping, with no inferred order of
# physical intermediates. The assignments of two Mg ions per nuclease and reversible loading
# before core recruitment are accounting assumptions based on the Complex Portal roster. Count
# both metals through RNA binding and enzyme recovery. A metal returns only on disassembly.
# Earlier preassembled enzymes keep their own supply, loss and clients.
# R-HSA-430028 and PMC2910272 motivate cytoplasmic DIS3L. Use only the exposed capped fragment
# after SMG6 cleavage, following doi:10.1038/nsmb.1530 Fig 1 as in l04_dis3l. Release one body
# equivalent and one cap remnant for DcpS. No additional SKI step or ATP cost.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for EXOSC2, EXOSC4,
# EXOSC5, EXOSC6, EXOSC9, DIS3L. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_dis3l as surveillance
from runs.contributions.bl_nta_exosc3 import client as exosc3_client
from runs.contributions.bl_nta_exosc7 import client as exosc7_client
from runs.contributions.bl_nta_exosc8 import client as exosc8_client
from runs.contributions.l07_slc41a1 import mg_in as mg
from runs.contributions.l09_turnover import Access
from runs.contributions.partner_exosc1 import free as exosc1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-592, complex-9606.tsv line 193. Cytoplasmic exosome complex, DIS3L variant. EXOSC9 Q06265 x1, EXOSC2 Q13868 x1, EXOSC7 Q15024 x1, EXOSC6 Q5RKV6 x1, DIS3L Q8TF46 x1, EXOSC8 Q96B26 x1, EXOSC4 Q9NPD3 x1, EXOSC5 Q9NQT4 x1, EXOSC3 Q9NQT5 x1, EXOSC1 Q9Y3B2 x1, Mg2+ CHEBI:18420 x2 bound on DIS3L. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 20531386, 17174896, 26726035, 23352926, 24525139. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Digestion(Component):
    source = 'R-HSA-430028 and PMC2910272 motivate cytoplasmic DIS3L. Use only the exposed capped fragment after SMG6 cleavage, following doi:10.1038/nsmb.1530 Fig 1 as in l04_dis3l. Release one body equivalent and one cap remnant for DcpS. No additional SKI step or ATP cost.'
    substrate: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recruitment = parameter(0.3 / (U * T), nonnegative=True)
    turnover = parameter(0.2 / T, nonnegative=True)
    capture = cycle(rate=recruitment * enzyme * substrate,
                    per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, occupied)], publish_extent=True)
    digest = cycle(rate=turnover * occupied, per_cycle=[
        spend(1, occupied), form(1, enzyme),
        form(1, body),
        form(1, cap),
    ], publish_extent=True)


exosc3 = exosc3_client.processed
exosc7 = exosc7_client.processed
exosc8 = exosc8_client.processed
exosc2 = cell.stock(cytosol, "free_exosc2", U)
exosc4 = cell.stock(cytosol, "free_exosc4", U)
exosc5 = cell.stock(cytosol, "free_exosc5", U)
exosc6 = cell.stock(cytosol, "free_exosc6", U)
exosc9 = cell.stock(cytosol, "free_exosc9", U)
nuclease = cell.stock(cytosol, "free_dis3l", U)
first = cell.stock(cytosol, "cpx_592_first", U)
second = cell.stock(cytosol, "cpx_592_second", U)
third = cell.stock(cytosol, "cpx_592_third", U)
four = cell.stock(cytosol, "cpx_592_four", U)
ring = cell.stock(cytosol, "cpx_592_ring", U)
cap_pair = cell.stock(cytosol, "cpx_592_cap_pair", U)
cap = cell.stock(cytosol, "cpx_592_cap", U)
scaffold = cell.stock(cytosol, "cpx_592_scaffold", U)
mono = cell.stock(cytosol, "cpx_592_mono", U)
loaded = cell.stock(cytosol, "cpx_592_loaded", U)
complete = cell.stock(cytosol, "cpx_592_complete", U)
engaged = cell.stock(cytosol, "cpx_592_rna", U)
parts: tuple[Component, ...] = (
    Access(pool=exosc2).named("cpx_592_exosc2_access"),
    synthesis(exosc2, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(exosc2, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=exosc4).named("cpx_592_exosc4_access"),
    synthesis(exosc4, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(exosc4, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=exosc5).named("cpx_592_exosc5_access"),
    synthesis(exosc5, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(exosc5, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=exosc6).named("cpx_592_exosc6_access"),
    synthesis(exosc6, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(exosc6, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=exosc9).named("cpx_592_exosc9_access"),
    synthesis(exosc9, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(exosc9, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=nuclease).named("cpx_592_nuclease_access"),
    synthesis(nuclease, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(nuclease, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=first).named("cpx_592_first_access"),
    Contact(left=exosc4, right=exosc9, joined=first).named("cpx_592_first_contact"),
    Access(pool=second).named("cpx_592_second_access"),
    Contact(left=exosc5, right=exosc8, joined=second).named("cpx_592_second_contact"),
    Access(pool=third).named("cpx_592_third_access"),
    Contact(left=exosc6, right=exosc7, joined=third).named("cpx_592_third_contact"),
    Access(pool=four).named("cpx_592_four_access"),
    Contact(left=first, right=second, joined=four).named("cpx_592_four_contact"),
    Access(pool=ring).named("cpx_592_ring_access"),
    Contact(left=four, right=third, joined=ring).named("cpx_592_ring_contact"),
    Access(pool=cap_pair).named("cpx_592_cap_pair_access"),
    Contact(left=exosc1, right=exosc2, joined=cap_pair).named("cpx_592_cap_pair_contact"),
    Access(pool=cap).named("cpx_592_cap_access"),
    Contact(left=cap_pair, right=exosc3, joined=cap).named("cpx_592_cap_contact"),
    Access(pool=scaffold).named("cpx_592_scaffold_access"),
    Contact(left=ring, right=cap, joined=scaffold).named("cpx_592_scaffold_contact"),
    Access(pool=mono).named("cpx_592_mono_access"),
    Contact(left=nuclease, right=mg, joined=mono).named("cpx_592_mono_contact"),
    Access(pool=loaded).named("cpx_592_loaded_access"),
    Contact(left=mono, right=mg, joined=loaded).named("cpx_592_loaded_contact"),
    Access(pool=complete).named("cpx_592_complete_access"),
    Contact(left=scaffold, right=loaded, joined=complete,
            on_rate=0.25 / (U * T)).named("cpx_592_complete_contact"),
    Digestion(
        substrate=surveillance.upstream,
        body=surveillance.pieces,
        cap=surveillance.cyt.caps,
        enzyme=complete,
        occupied=engaged,
    ).named("cpx_592_digest"),
)
start: dict[Stock, Quantity] = {
    exosc2: 1 * U,
    exosc4: 1 * U,
    exosc5: 1 * U,
    exosc6: 1 * U,
    exosc9: 1 * U,
    nuclease: 1 * U,
    first: 0 * U,
    second: 0 * U,
    third: 0 * U,
    four: 0 * U,
    ring: 0 * U,
    cap_pair: 0 * U,
    cap: 0 * U,
    scaffold: 0 * U,
    mono: 0 * U,
    loaded: 0 * U,
    complete: 0 * U,
    engaged: 0 * U,
}
