"""Cytosolic acetoacetate ligation competes with acyl activation for CoA.

Q86V21 GO:0030729, RHEA:16117 and Reactome TAS rows 517208/517212.
Purified rat liver activity (PMID 6539623) requires ATP and CoA with
equimolar acetoacetyl-CoA, AMP and diphosphate products. Assume buffered
metal ions and protons. No rate conversion from the animal preparation.
Cytosolic substrate is a supplied pulse. Do not draw directly on matrix
ketones or pool the product with mitochondrial OXCT2 output.

Compare 0 and 0.5 U acetoacetate with 0.5 U each acetate and free CoA.
Follow competing ligation extents and shared AMP. Each product retains
one CoA. Further cytosolic acetoacetyl-CoA use is outside this step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l01_naa80 import coa
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcetoacetateLigation(Component):
    source = (
        "Q86V21 RHEA:16117. Assume dilute substrates and 1 T conversion "
        "at unit inputs to compare with other cytosolic ligases."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ligate = cycle(
        rate=activity * enzyme * substrate * free * atp,
        per_cycle=[
            spend(1, substrate), spend(1, free), spend(1, atp),
            form(1, product), form(1, amp), form(1, ppi),
        ],
        publish_extent=True,
    )


aacs = cell.stock(cytosol, "active_aacs", U)
acetoacetate = cell.stock(cytosol, "acetoacetate", U)
acetoacetyl_coa = cell.stock(cytosol, "acetoacetyl_coa", U)
start: dict[Stock, Quantity] = {aacs: 1 * U, acetoacetate: 0 * U, acetoacetyl_coa: 0 * U}
reaction = AcetoacetateLigation(
    enzyme=aacs, substrate=acetoacetate, free=coa, atp=atp_c,
    product=acetoacetyl_coa, amp=amp, ppi=ppi,
)
parts: tuple[Component, ...] = (
    reaction,
    # Split cytosolic CoA proportionally at two pool equivalents per T.
    pt.synthesis(aacs, 0.1 * U / T, source="Assume replacement balances initial losses."),
    pt.degradation(aacs, 0.1 / T, source="Borrow the ACSL1 10 T effective lifetime."),
)


# AACS (UniProt Q86V21, RHEA:16117) supplies the cytosol pool read by AcetoacetateLigation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AACS", aacs, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
