"""R-HSA-2213205. Which fibril patches retain secreted XII and XIV?

PMIDs 8207089 (distribution with type I) and 1400327 (fetal bovine
cartilage) motivate restricted co-localization scenarios. Use Reactome
associations as effective retention, possibly indirect. Exclusive
patches are an assumption about finite surface availability, without
implying a common epitope. Select small XII as in l02_mmp12. Count
type I sites by mature crosslink markers and type II by incorporated
COMP-generated pairs. Do not convert hepatocyte COL14A1 totals to
secreted trimer concentrations in these tissues.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_col14a1 import secreted
from runs.contributions.l02_comp import pairs
from runs.contributions.l02_hlpyr import mature
from runs.contributions.l02_mmp12 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrilAccess(Component):
    source = "Use decorin allocation of two pools/T for free trimers and patches."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


class FibrilRetention(ProteoglycanRetention):
    source = "Match XIV:VI 1/(U T) encounter and 4 T residence to isolate abundance effects."


xii_ii, xiv_i, xiv_ii = states = tuple(
    cell.stock(cytosol, "matrix_facit_" + name, U) for name in ("xii_ii", "xiv_i", "xiv_ii")
)
parts: tuple[Component, ...] = (
    *(FibrilAccess(pool=pool).named("facit_access_" + tag)
      for tag, pool in (("xii", free), ("xiv", secreted), ("i", mature), ("ii", pairs))),
    FibrilRetention(core=free, partner=pairs, bound=xii_ii).named("facit_xii_ii"),
    FibrilRetention(core=secreted, partner=mature, bound=xiv_i).named("facit_xiv_i"),
    FibrilRetention(core=secreted, partner=pairs, bound=xiv_ii).named("facit_xiv_ii"),
)
# At equal secreted XIV compare VI retention after COMP assembly.
# Count one FACIT trimer per contact. Each II complex also holds
# two type II trimers. XIV:I retains one intact crosslink marker.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
