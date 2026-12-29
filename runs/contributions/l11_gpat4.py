"""Feed GPAT3 from glycerol-3-phosphate and SCD5-derived oleoyl-CoA.

Remove the preloaded LPA pulse to isolate de novo PA. Count one oleoyl
chain in LPA and two in dioleoyl PA. Each transfer frees one CoA and
only the first uses glycerol-3-phosphate, competing with GPD1 and PGP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_gpat3 import OleoylLPAAcylation, lpa
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GlycerolAcylation(OleoylLPAAcylation):
    source = (
        "Q86UL3 RHEA:15325. PMID 18238778 microsomal GPAT4 long-chain "
        "acyl-CoA specificity and oleate tracing support oleoyl donor. "
        "Follow sn-1 acylation only. Reuse GPAT3 transfer stoichiometry "
        "with glycerol-3-phosphate as acceptor. Assume low occupancy "
        "and matching 1/T turnover at unit substrates."
    )


enzyme = cell.stock(cytosol, "er_active_gpat4", U)
parts: tuple[Component, ...] = (
    GlycerolAcylation(active=enzyme, donor=oleoyl, acceptor=glycerol3p, product=lpa, released=coa),
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced insertion at 1 U as for GPAT3."),
    degradation(enzyme, 0.05 / T, source="Borrow GPAT3 20 T mean ER lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
