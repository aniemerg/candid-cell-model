"""Q13610, PMID 29065309. PWP1 promotes Pol I transcription.
Use local rDNA accessibility as a coarse mechanism, informed by
PWP1 chromatin effects at the separate 5S locus (PMID 30361412).
No direct POLR1E activation, specific histone mark or mammalian
nutrient-dependent import law inferred. POLR1E is already present
in assembled polymerase. Restrict the input to competent nucleolar
PWP1 in a permissive context. At fixed wrapped sites compare Pol I
recruitment and 47S supply across PWP1 pulses. Each site transfers
once per exposure, without changing total SL1 allocations.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import delivery_sources
from runs.contributions.l07_sl1 import sl1_ready
from runs.contributions.l07_wrapping import wrapped
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PwpExposure(Component):
    source = (
        "Assume rapid PWP1 exchange with sites dilute relative to "
        "nucleolar protein. Add the basal 0.1/T unwrapping hazard at "
        "1 U, with that amount also the half-response. Hepatocyte "
        "totals cannot identify competent protein at rDNA."
    )
    regulator: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    maximum = parameter(0.2 / T, nonnegative=True)
    expose = flow(source=wrapped, target=exposed,
                  rate=maximum * wrapped * regulator / (1 * U + regulator), publish_total=True)


active = cell.stock(nucleus, "nucleolar_pwp1", U)
parts: tuple[Component, ...] = (
    PwpExposure(regulator=active, wrapped=wrapped, exposed=sl1_ready),
    synthesis(active, 0 * U / T, source="Optional nucleolar delivery."),
    degradation(active, 0.1 / T, source="Borrow 10 T nucleolar FBL lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_pwp1 = measured_lifetime("PWP1", active)
parts = life_pwp1.renew(parts)
start.update(life_pwp1.start)


# Human PWP1 (UniProtKB Q13610, GO:0005730 nucleolus, IDA, PMID 29065309) supplies
# PwpExposure.
# Nucleolar PWP1 supports RNA polymerase I transcription. Consider the available regulatory
# protein. Its abundance does not define a specific promoter occupancy or catalytic rate. PMID
# 29065309.
# Supply an available nucleolar regulator. No additional Pol I or transcript is introduced.
# Apply one folding step before effective nuclear entry.
# Supply the lifetime owner's arrival pool. Its renewal still chooses any early loss and
# stabilization.
# Human Protein Atlas hepatocytes, ENSG00000136045, 57.3 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 501/400 T from the UniProt chain length. Select PWP1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "PWP1", life_pwp1.arrival, location="nucleus", route="fold_entry",
    resident=True, residues=501, ncpm=57.3, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
