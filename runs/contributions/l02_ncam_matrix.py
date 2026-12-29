"""R-HSA-375151. PMID 2809592 measured soluble N-CAM 110 binding
to native collagens (Kd 2.0–9.3 nM across conditions and types).
Transfer recognition qualitatively to the shared neural surface
NCAM1 cohort. No conversion from solution molarity to patch U.

Select III trimers and VI tetramers. Assume one accessible contact
per native matrix unit, excluding concurrent agrin engagement by
that NCAM1 for the duration. Borrow agrin 1/(U T) association and
0.1/T release without ranking ligands. At fixed NCAM1 and agrin
vary available matrix and compare agrin allocation to PTPRS.
Include both contacts and agrin-bound in NCAM1 totals and count
three III chains or four of each VI chain in matrix contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_agrn_neural import ncam
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_col6 import secreted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuralMatrixContact(ProteoglycanRetention):
    source = __doc__


iii = cell.stock(cytosol, "neural_ncam1_collagen_iii", U)
vi = cell.stock(cytosol, "neural_ncam1_collagen_vi", U)
parts: tuple[Component, ...] = (
    Access(pool=ncam).named("neural_ncam1_ligand_choice"),
    NeuralMatrixContact(core=ncam, partner=third, bound=iii, off=0.1/T).named("ncam1_iii"),
    NeuralMatrixContact(core=ncam, partner=secreted, bound=vi, off=0.1/T).named("ncam1_vi"),
)
start: dict[Stock, Quantity] = {iii: 0 * U, vi: 0 * U}
