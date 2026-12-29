"""GP-Q9NPH0-0006644. ACP6 hydrolyses the LPA that tafazzin would acylate.

PMID 10506173 (Hiroyama and Takenawa 1999, human LPAP cloned and
expressed; abstract read) reports that lysophosphatidic acid phosphatase
is mitochondrial, that deleting its signal peptide abolishes both the
activity and the mitochondrial localization, and that cells stably
expressing it hold less phosphatidic acid, phosphatidylglycerol and
cardiolipin. The paper reads this as regulation of mitochondrial lipid
metabolism by hydrolysis of LPA to monoacylglycerol.

The inner-membrane LPA pool is already here: l03_tafazzin acylates it
with a chain from phosphatidylglycerol, giving the phosphatidic acid
that l03_crls1 turns into cardiolipin. Nothing else touched LPA. Here
ACP6 removes its phosphate, giving monoacylglycerol and one shared
matrix phosphate.

Another component sees exactly the reported pattern. With ACP6 active,
less LPA reaches tafazzin, so less phosphatidic acid returns to the
CRLS1 leaflet and less cardiolipin is made, while the glycerophosphate
backbone leaves the pathway as monoacylglycerol. Tafazzin and ACP6 now
compete for the same lysolipid, and the phosphate joins the pool that
ATP synthase and the matrix carriers use.

The monoacylglycerol product has no consumer in this cell, so it
accumulates; no matrix monoacylglycerol lipase is modeled. LPA starts
empty in l03_tafazzin, so the default cell is unchanged. The abstract
reports no kinetic constants, the chain selectivity is unresolved, and
the acid phosphatase activity of the prostatic homolog is left aside.
Phosphate is conserved: one leaves each lysolipid. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_tafazzin import lpa
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysolipidHydrolysis(Component):
    source = (
        "PMID 10506173 for the reaction, the compartment and the "
        "direction of its effect on phosphatidic acid, "
        "phosphatidylglycerol and cardiolipin; it gives no rate. "
        "Assumed 1/(U T) at unit enzyme and lysolipid, the dilute "
        "encounter scale that l03_tafazzin and l03_crls1 use for the "
        "same leaflet, so hydrolysis and transacylation compete on "
        "equal terms at unit stocks. Water and protons buffered. The "
        "enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    lysolipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * lysolipid,
                      per_cycle=[move(1, lysolipid, product), form(1, pi)],
                      publish_extent=True)


active = cell.stock(matrix, "inner_membrane_acp6", U)
product = cell.stock(matrix, "inner_membrane_monoacylglycerol_16_0", U)
parts: tuple[Component, ...] = (
    LysolipidHydrolysis(enzyme=active, lysolipid=lpa, product=product,
                        pi=phosphate).named("l03b_acp6_lpa_hydrolysis"),
    synthesis(active, 0.05 * U / T, source="Assume balanced membrane delivery at unit enzyme, as for tafazzin."),
    degradation(active, 0.05 / T, source="Borrow the 20 T tafazzin lifetime of l03_tafazzin."),
)
# LPA keeps its policy with its owner in l03_tafazzin and phosphate in
# l10_respiration. Illustrative: supply LPA and PG and compare
# cardiolipin with ACP6 at zero and at unit amount.
start: dict[Stock, Quantity] = {active: 1 * U, product: 0 * U}
