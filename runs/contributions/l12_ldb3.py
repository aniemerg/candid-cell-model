"""O75112. PMID 10427098 supports ACTN2 recognition by ZASP.
PMC2630697 tests the FATZ1 C-terminal ligand against the ZASP
PDZ domain. Represent one limiting PDZ site on each mobile ZASP
during early skeletal Z-disc organization. Resolve unmodified
ligands only. No assumption of competition at separate LIM domains.

At fixed ACTN2 compare direct ZASP occupancy and MYOZ1 available
to calcineurin as ZASP varies. Each contact retains one ZASP and
either an ACTN2 dimer or MYOZ1. Restrict access to free precursors,
without further assembly in this pulse. Hepatocyte totals cannot
set fast skeletal muscle amounts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn3 import scaffold, dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZaspSite(BAF45Binding):
    source = (
        "Assume one accessible terminus per dimer and exclusive PDZ "
        "occupancy. Match MYOZ1 contacts at 1/(U T) and 0.5/T "
        "escape for both ligands, without inferring equal affinity "
        "from fragment assays."
    )


mobile, actinin, fatz = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_skeletal_ldb3", "ldb3_pdz_actn2_dimer", "ldb3_pdz_myoz1",
))
parts: tuple[Component, ...] = (
    ZaspSite(scaffold=mobile, partner=dimer, assembled=actinin).named("zasp_actinin"),
    ZaspSite(scaffold=mobile, partner=scaffold, assembled=fatz).named("zasp_fatz1"),
    Access(pool=mobile).named("zasp_pdz_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
