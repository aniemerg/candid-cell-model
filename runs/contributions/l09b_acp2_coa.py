"""ACP2 dephosphorylates CoA in the lysosomal lumen.

MAR07731 (Human-GEM 2.2.0, pantothenate and CoA metabolism):
CoA[l] + H2O[l] -> dephospho-CoA[l] + Pi[l], gene rule ACP2
(UniProt P11117). The GEM gives the direction and the stoichiometry
and states no kinetic values, so the rate form here is borrowed and
the coefficient assumed.

Reused, not duplicated. The mature lysosomal enzyme is the
`active_acp2` cohort of l10_acp2, which owns its optional delivery
and its 20 T loss; it is read here and retained, as a catalyst
should be. Permissive lumenal acid is the same `acid` term that
module uses, from l08_ent3, so this reaction stops when the lumen is
not acidified, which is the relevant cell state for an acid
phosphatase. The released Pi goes into the one lysosomal phosphate
pool l10_acp2 declares, the same pool its 5'-dNMP hydrolyses fill,
so a CoA pulse and a dNMP pulse are visible to each other through
that pool.

How this affects an existing pathway's substrate. The CoA backbone is
conserved: one lumenal CoA becomes one lumenal dephospho-CoA, the
immediate precursor that COASY rephosphorylates in the last step of
CoA synthesis. The cell already carries a cytosolic `dephospho_coa`
pool for that step, and this element deliberately does not feed it:
no transporter for dephospho-CoA across the lysosomal membrane is
documented in the source or built here, so the lumenal product
accumulates as a separate, accounted pool rather than being credited
to the cytosolic precursor. Treating the two as one pool would be the
tempting shortcut and would invent a transport step; the gap is
recorded instead, and is the first thing to replace if a carrier is
identified. What the lysosome does see immediately is the phosphate.

What the rate absorbs, and the illustrative start. One coefficient
stands for enzyme specific activity on this substrate, water (taken
as buffered, as in l10_acp2) and the pH dependence beyond the linear
acid term. 1 per U per U per T, giving 1 per T maximal cleavage at
unit enzyme and permissive acid, is borrowed from the 5'-dNMP route
of l10_acp2 and is assumed: the GEM asserts no rate, and ACP2
specificity for CoA over 5'-nucleotides is not resolved, so this
element treats the two substrates as equally handled, which is a
hypothesis. Lumenal CoA starts empty and has no producer here,
because its physiological source is autophagic delivery of
CoA-containing material, which this cell does not yet route to the
lumen; the route is therefore silent until CoA is supplied.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import (Component, Quantity, Stock, T, U, cycle, form, move,
                       parameter, reads_amount)
from runs.contributions.l08_ent3 import acid, lysosome
from runs.contributions.l10_acp2 import active, pi
from runs.nuclear_inventory import cell


class LuminalCoaHydrolysis(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    acidity: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * U * T), nonnegative=True)
    hydrolyze = cycle(rate=cleavage * enzyme * acidity * ester,
                      per_cycle=[move(1, ester, product), form(1, phosphate)],
                      publish_extent=True)


coa = cell.stock(lysosome, "coenzyme_a", U)
product = cell.stock(lysosome, "dephospho_coa", U)
parts: tuple[Component, ...] = (
    LuminalCoaHydrolysis(enzyme=active, ester=coa, product=product, phosphate=pi,
                         acidity=acid).named("l09b_acp2_dephosphorylates_coa"),
)
# Illustrative start: both lumenal pools empty. The enzyme, the lumenal
# phosphate pool and the acid term keep their declarations, starts and
# policies with l10_acp2 and l08_ent3. Compare released phosphate and
# accumulated lumenal dephospho-CoA against the 5'-dNMP route at a matched
# CoA pulse, and with the lumen not acidified.
start: dict[Stock, Quantity] = {coa: 0 * U, product: 0 * U}
