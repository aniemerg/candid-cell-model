"""A formylation-dependent matrix elongation opportunity.

Q13686 GO:0160290 provides the net two-oxidation balance. Human cell
work (PMID 28472312) motivates a requirement for f5C34 for the tracked
mitochondrial decoding class. Only that class is represented. Charging
of other forms is outside scope. Supply an already methylated carrier
pulse, pool the intermediate and assume Fe(II) available. At unit enzyme
and substrates assume 0.5/T net oxidation, with the second step rapid.
Water is implicit. Use the existing matrix charging and elongation scales
for a subsequent methionine demand. Both enzymes renew over 20 T as in
the RARS2 example. New peptide demand and all rates are illustrative.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l03_ears2 as glu, l03_mrps10 as mito, l03_rars2 as arg
from runs.contributions import l03_tmlhe as ox, l10_idh3 as idh
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Formylation(Component):
    source = "Q13686. Two oxygen and two 2-oxoglutarate equivalents per completed site."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * active * substrate * oxygen * keto,
        per_cycle=[
            spend(1, substrate), spend(2, oxygen), spend(2, keto),
            form(1, product), form(2, succinate), form(2, gas),
        ],
        publish_extent=True,
    )


class MetCharging(arg.ArgCharging):
    source = "Borrow RARS2 stoichiometry. Its amino acid port arg carries methionine here."


class MetExtension(glu.GluElongation):
    source = "PMID 28472312. Borrow EARS2 example turnover for the f5C-dependent step."


active = cell.stock(matrix, "active_alkbh1", U)
mars2 = cell.stock(matrix, "active_mars2", U)
met = cell.stock(matrix, "methionine", U)
methyl = cell.stock(matrix, "met_trna_m5c", U)
formyl = cell.stock(matrix, "met_trna_f5c", U)
charged = cell.stock(matrix, "charged_met_trna_f5c", U)
extended = cell.stock(matrix, "met_extended_peptide", U)
oxidation = Formylation(
    active=active, substrate=methyl, product=formyl, oxygen=ox.oxygen,
    keto=idh.alpha_ketoglutarate, succinate=ox.succinate, gas=idh.co2,
)
charging = MetCharging(
    active=mars2, arg=met, uncharged=formyl, charged=charged, atp=atp_m, amp=arg.amp, ppi=arg.ppi,
)
extension = MetExtension(
    ribosomes=mito.small, donor=charged, free=formyl, acceptor=glu.extended, product=extended,
)
parts: tuple[Component, ...] = (
    oxidation, charging, extension,
    *(part for enzyme in (active, mars2) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Effective matrix import and maturation."),
        degradation(enzyme, 0.05 / T, source="Assumed 20 T mean lifetime."),
    )),
)
# Optional methylated carrier pulse. Preserve basal matrix oxygen demand.
start: dict[Stock, Quantity] = {
    active: 1 * U, mars2: 1 * U, met: 1 * U, methyl: 0 * U,
    formyl: 0 * U, charged: 0 * U, extended: 0 * U,
}


# Human ALKBH1 (UniProtKB Q13686, GO:0005759 mitochondrial matrix, TAS, PMID 28472312)
# supplies Formylation.
# ALKBH1 contributes to formylcytidine formation in mitochondrial methionine tRNA. Consider
# the matrix enzyme for this reaction. Other locations are outside this question. PMID
# 28472312, GO:0160290.
# One competent chain supplies the mitochondrial tRNA modification reaction. Do not assume a
# cleaved leader. Combine entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000100601, 11.9 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 389/400 T from the UniProt chain length. Select ALKBH1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "ALKBH1", active, location="matrix", route="entry",
    resident=True, residues=389, ncpm=11.9, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
