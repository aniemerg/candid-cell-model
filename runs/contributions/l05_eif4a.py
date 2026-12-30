"""ATP-dependent enhancement of recruitment to eIF4G-bound MAP1B.

P60842, R-HSA-72737 (TAS) and CPX-2666 roster support cytosolic eIF4A1
with eIF4G and eIF4E. In reconstituted yeast initiation, ATP hydrolysis
enhanced recruitment even for a low-structure template (PMC5726853,
Fig 1). Borrow this direction, without imposing a structure threshold
or attributing all cap recruitment to this isoform. l05_cap.translate
retains basal loading and completes starts from both routes.

One ATP per extra start is a minimal bookkeeping cost. Repeated unwinding,
unproductive hydrolysis and phosphate are implicit. At the illustrative
1 U enzyme and ATP references, give this route half the basal coefficient
so the shared ribosome ceiling can limit both. All units are arbitrary.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l05_cap as cap, l10_exchange as energy, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HelicaseRecruitment(Component):
    source = "P60842 CPX-2666 and PMC5726853. Reuse licensed caps and retain active helicase."
    helicase: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    efficiency = parameter(0.5 / (U * U * U * T), nonnegative=True)
    recruit = cycle(
        rate=efficiency * helicase * licensed * free * atp,
        per_cycle=[spend(1, free), spend(1, atp), form(1, engaged), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_eif4a1", U)
recruitment = HelicaseRecruitment(
    helicase=active, licensed=cap.licensed, free=tr.free, engaged=cap.engaged,
    atp=energy.atp_c, adp=energy.adp_c,
)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced supply at 1 U active eIF4A1.")
loss = degradation(active, 0.1 / T, source="Assume 10 T mean lifetime, slower than cap exchange.")
parts: tuple[Component, ...] = (supply, loss, recruitment)
start: dict[Stock, Quantity] = {active: 1 * U}


# Human P60842, PDB 8OZ0 and PMID 38287194. One free EIF4A1 is available for recruitment.
# CPX-2666 and the alternate CPX-5635 require separate partners. Each occupied helicase is
# withheld from free-chain turnover until release.
# Select EIF4A1 in expression_sources.DETAILED for one translated chain per completion and a
# mean 406/400 T wait from the reviewed human UniProtKB chain length. Baseline synthesis
# otherwise stays in place. Assume one 1/T folding step. Start with the target mRNA amount.
# Optional HEPATOCYTE weighting uses Human Protein Atlas hepatocyte RNA, ENSG00000161960 at
# 0 nCPM. This relative input does not measure free factor abundance or its lifetime.
expression_birth = delivery_sources.replace_supply(
    parts, "EIF4A1", active, location="cytosol", route="fold",
    resident=True, residues=406, ncpm=0.0, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
