"""Q8N335, RHEA:11092. PMID 19666841 reports GPD1L activity
in a heterologous cardiac channel system. Restrict the comparison
to soluble substrates and enzyme. No inference of local PKC activity
from bulk glycerol phosphate.

Reuse the GPD1 buffered pH 7 equilibrium ratio of 3.07e-5
(NIST doi:10.1063/1.555939 p.529, 309.70 K). Same chemistry
requires the same equilibrium in this volume. Matching reduction
coefficients of 0.5/(U² T) are an assumption per U of active sites.

At fixed GPD1, add GPD1L to a DHAP and NADH pulse. Follow GPAT4
acylation and LDH competition. Each net DHAP reduction adds one
glycerol phosphate and one NAD+ at the expense of one NADH.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l03_gpd1 import CytosolicGPD1, feedback_sulfate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_fbp2 import dhap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


active = cell.stock(cytosol, "active_gpd1l", U)
# Keep GPD1L sulfate-neutral. GPD1's feedback evidence is isoform-specific.
route = CytosolicGPD1(sulfate=feedback_sulfate, residual=1, active=active,
                      alcohol=glycerol3p, ketone=dhap, oxidized=nad, reduced=nadh).named("gpd1l")
# GPD1L (UniProt Q8N335, RHEA:11092) supplies the cytosol pool read by CytosolicGPD1.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "GPD1L", active, 0 * U / T,
    source='Optional soluble enzyme pulse.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow GPD1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
