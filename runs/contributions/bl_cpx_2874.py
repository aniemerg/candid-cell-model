'Human Complex Portal CPX-2874, complex-9606.tsv line 2440. MiDAC histone deacetylase complex, HDAC1 variant. HDAC1 Q13547 x2, MIDEAS Q6PJG2 x2, DNTTIP1 Q9H147 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32591534, 25653165.'

# MiDAC with two HDAC1 chains. PMID 32591534, PDB 6Z2K and EMD-11041 support the HDAC1
# assembly. Use the same MIDEAS and DNTTIP1 arm for both variants, with DNTTIP1 diverted from
# MFAP1. Count two arms per completed enzyme.
# Assume two independently accessible catalytic sites per complete assembly. Use the H3K27ac
# cohort of l04_mier2 as an illustrative substrate without assigning a locus. Return one
# unmarked site and one acetate per hydrolysis. Water is buffered. No partial enzyme acts on
# histones.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for MIDEAS. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_cbx4_sumo import hdac as hdac
from runs.contributions.l07_sin3b import Sin3bErasure, acetate
from runs.contributions.l09_turnover import Access
from runs.contributions.partner_dnttip1 import free as dnttip1
from runs.nuclear_inventory import acetylated, unmarked
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2874, complex-9606.tsv line 2440. MiDAC histone deacetylase complex, HDAC1 variant. HDAC1 Q13547 x2, MIDEAS Q6PJG2 x2, DNTTIP1 Q9H147 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32591534, 25653165. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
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
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


mideas = cell.stock(nucleus, "free_mideas", U)
pair = cell.stock(nucleus, "cpx_2874_pair", U)
half = cell.stock(nucleus, "cpx_2874_half", U)
complete = cell.stock(nucleus, "cpx_2874_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=mideas).named("cpx_2874_mideas_access"),
    synthesis(mideas, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(mideas, 0.1 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=pair).named("cpx_2874_pair_access"),
    Contact(left=mideas, right=dnttip1, joined=pair).named("cpx_2874_pair_contact"),
    Access(pool=half).named("cpx_2874_half_access"),
    Contact(left=pair, right=hdac, joined=half).named("cpx_2874_half_contact"),
    SymmetricContact(single=half, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_2874_complete_contact"),
    Sin3bErasure(catalyst=complete, substrate=acetylated, available=unmarked, product=acetate,
                 activity=(2 * 0.3) / (U * T)).named("cpx_2874_erase"),
)
start: dict[Stock, Quantity] = {
    mideas: 0.5 * U,
    pair: 0 * U,
    half: 0 * U,
    complete: 0 * U,
}
