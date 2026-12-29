"""Q969S3 PMID 33711283. Mammalian hematopoietic evidence links
HECTD1 to ZNF622 ubiquitination and degradation. Select the accessible
free cytosolic fraction, excluding 60S-bound factor. When supplying HECTD1,
exclude the fraction of basal loss attributed to its activity. At fraction
one only HECTD1-dependent retirement remains. Compare free HECTD1
availability for HSP90 and ZNF622 entry into DNAJC21 remodeling.
No inference about the sign of net translation changes. Include
tagged, proteasome-bound and peptide equivalents in ZNF622 totals.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_flow
from runs.contributions import l06_znf622 as z, l09_hectd1 as h
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Degradation


class ZnfCapture(PerRecognition):
    source = (
        "Borrow HECTD1 binding at 1/(U T), 2 T residence and 1/T "
        "commitment at unit E2 packages. One package commits one "
        "client to disposal, chain linkage unresolved."
    )


class LossPartition(Component):
    source = "Resolve the full route at fraction one with a ligase pulse."
    basal: Flow = reads_flow(U / T)
    fraction = parameter(0, within=(0, 1))
    indirect = control(target=basal, replace=basal.baseline * (1 - fraction))


bound, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "hectd1_znf622", "tagged_znf622", "proteasome_znf622", "znf622_peptide_equivalents",
    )
)
loss = next(p for p in z.parts if isinstance(p, Degradation) and p.protein is z.zinc)
capture = ZnfCapture(ligase=h.active, client=z.zinc, bound=bound, package=h.donor, tagged=tagged)
parts: tuple[Component, ...] = (
    capture, LossPartition(basal=loss.degrade), Access(pool=bound).named("hectd1_znf622_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_znf622"),
    Process(bound=busy, free=free, products=products).named("process_znf622"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bound, tagged, busy, products)}
