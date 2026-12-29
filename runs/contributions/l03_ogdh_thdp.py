"""RC-69982. Apo OGDH takes thiamine diphosphate and magnesium.

Reactome R-HSA-69982 is the alpha-ketoglutarate dehydrogenase E1
holoenzyme: OGDH Q02218 with thiamine diphosphate (ChEBI:58937),
magnesium (ChEBI:18420) and water, citing PMIDs 2188967, 35272141 and
9727038; the record was read from the queue and the papers were not.
The curated state is the loaded E1, not the bare chain.

l10_dlst runs the 2-oxoglutarate cycle on a ThDP-loaded OGDH pool with
calcium sensitivity, and l03_kgd4 docks DLD onto it, but that pool was
supplied whole: no cofactor could limit it, and the magnesium was
implicit. l03_pdhb loads the two ThDP sites of the pyruvate complex
from the matrix pool that SLC25A19 fills, and l03_slc25a19 notes that
apo cohorts of these complexes take matrix ThDP and free magnesium.

Here a cohort of apo OGDH takes one thiamine diphosphate and one
magnesium and joins the loaded E1 pool.

Another component sees thiamine and magnesium supply reach the cycle.
With matrix ThDP short, loading waits behind the pyruvate complex and
the DHTKD1 cohort, so less succinyl-CoA and NADH come from
2-oxoglutarate and more 2-oxoglutarate stays for the transaminases and
the dioxygenases; with magnesium short, as when MRS2 is low, the same
happens, and the magnesium bound here is magnesium not available to
PDP1 in l03_pdpr or the NT5M sites of l03_nt5m.

The background supply of loaded E1 in l10_dlst is kept, as for the
other explicit cohorts here, so the default cell is unchanged and the
apo cohort starts empty. One of each cofactor per chain, with both
retained until the enzyme retires; the second ThDP site of the
functional dimer, the water of the record and any order of binding are
not resolved. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_pdpr import mg
from runs.contributions.l06_tpk1 import tpp_m
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dlst import e1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class E1CofactorLoading(Component):
    source = (
        "R-HSA-69982 for the membership of the holoenzyme; the record "
        "gives no rate or copy number. Assumed one ThDP and one Mg per "
        "chain, loaded in one lumped step at 1/(U U T), the association "
        "scale l03_pdhb borrows for the pyruvate complex sites. Both "
        "cofactors stay bound. Water is buffered."
    )
    apo: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=loading * apo * donor * metal,
                 per_cycle=[move(1, apo, holo), spend(1, donor), spend(1, metal)],
                 publish_extent=True)


apo = cell.stock(matrix, "apo_ogdh", U)
# Measured: non-dividing primary human hepatocyte OGDH half-lives 73.339
# and 74.469 h (Mathieson et al., PMID 29449567, row 3184, gene-level).
# Mean on the 10 min per T clock this family uses, applied to the apo
# chain as a proxy; the loaded pool keeps its own loss in l10_dlst.
loss = 0.693147 / (73.904 * 6 * T)
parts: tuple[Component, ...] = (
    E1CofactorLoading(apo=apo, donor=tpp_m, metal=mg, holo=e1).named("l03b_ogdh_cofactor_loading"),
    Access(pool=apo).named("l03b_apo_ogdh_access"),
    synthesis(apo, 0 * U / T, source="Optional apo OGDH cohort. The loaded supply stays in l10_dlst."),
    degradation(apo, loss, source="Hepatocyte OGDH half-life proxy above, for the unloaded chain."),
)
# Matrix ThDP and free magnesium keep their policies in l06_tpk1,
# l03_slc25a19 and l03_pdpr, and the loaded E1 its supply and loss in
# l10_dlst. Illustrative: supply apo OGDH and vary thiamine input or
# MRS2, then compare succinyl-CoA, NADH and PDC activity.
start: dict[Stock, Quantity] = {apo: 0 * U}
