'Human Complex Portal CPX-6383, complex-9606.tsv line 822. Katanin complex, KATNAL2-KATNBL1 variant. KATNAL2 Q8IYT4 x6, KATNBL1 Q9H079 x6, ATP CHEBI:15422 x6 bound on KATNAL2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 28783150, 29752405, 28436967.'

# An ATP-bound KATNAL2 and KATNBL1 ring may reserve one microtubule position. Count six
# regulator and six catalytic chains and six ATP per fully loaded ring. The competing KATNA1
# and KATNAL1 pathways can use neither a held regulator nor a held position.
# Both this variant and full decoration are inferred. Reactome R-HSA-9996138 lists
# alternatives. PMID 26929214 supports competition on related catalytic chains. UniProt Q8IYT4
# GO:0008017 is electronic evidence for microtubule association. Restrict co-availability to a
# mitotic cohort. Assume one ATP per pair, two triples per ring and a reversible pre-catalytic
# contact only. No tubulin movement or ATP hydrolysis is assigned to docking. Disassembly
# recovers intact ATP. Keep the occupied position in the total of l01_katanin.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6367 import katnal2 as katnal2
from runs.contributions.l01_katanin import positions
from runs.contributions.l01_katnbl1 import mobile as regulator
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c as atp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-6383, complex-9606.tsv line 822. Katanin complex, KATNAL2-KATNBL1 variant. KATNAL2 Q8IYT4 x6, KATNBL1 Q9H079 x6, ATP CHEBI:15422 x6 bound on KATNAL2. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 28783150, 29752405, 28436967. Reversible bookkeeping contacts, assumed rates in U and T.'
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


pair = cell.stock(cytosol, "cpx_6383_pair", U)
loaded = cell.stock(cytosol, "cpx_6383_loaded", U)
two = cell.stock(cytosol, "cpx_6383_two", U)
three = cell.stock(cytosol, "cpx_6383_three", U)
complete = cell.stock(cytosol, "cpx_6383_complete", U)
docked = cell.stock(cytosol, "cpx_6383_lattice_contact", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_6383_pair_access"),
    Contact(left=katnal2, right=regulator, joined=pair).named("cpx_6383_pair_contact"),
    Access(pool=loaded).named("cpx_6383_loaded_access"),
    Contact(left=pair, right=atp, joined=loaded).named("cpx_6383_loaded_contact"),
    Access(pool=two).named("cpx_6383_two_access"),
    SymmetricContact(single=loaded, joined=two).named("cpx_6383_two_contact"),
    Access(pool=three).named("cpx_6383_three_access"),
    Contact(left=two, right=loaded, joined=three).named("cpx_6383_three_contact"),
    Access(pool=complete).named("cpx_6383_complete_access"),
    SymmetricContact(single=three, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_6383_complete_contact"),
    Contact(left=complete, right=positions, joined=docked,
            on_rate=0.1 / (U * T),
            off_rate=0.1 / T).named("cpx_6383_dock"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    loaded: 0 * U,
    two: 0 * U,
    three: 0 * U,
    complete: 0 * U,
    docked: 0 * U,
}
