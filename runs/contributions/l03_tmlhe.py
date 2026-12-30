"""Couple carnitine precursor production to the existing IDH3 pulse.

R03 Q9NVH6 rows 716333-34 (IDA) and 716342 (matrix). Exclude isoform
Q9NVH6-2 per negative annotation 716322. Human TMLH product assignment
by NMR (PMID 28045275) supports tracking only the (2S,3S) stereoisomer.
No conversion to mature carnitine is implied. Compare TML pulses against
the same isocitrate input, counting one succinate per precursor made.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l10_idh3 import alpha_ketoglutarate, co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrimethyllysineHydroxylation(Component):
    source = (
        "RHEA:14181 in GO:0050353. Fe(II) is included in active enzyme. "
        "Assume linear dependence on each substrate at low availability. "
        "Illustrative 0.5/T initial fractional use of 2-oxoglutarate "
        "at unit cosubstrates and catalyst, on a 2 T response scale."
    )
    enzyme: Stock = reads_amount(U)
    tml: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * tml * oxygen * ketoacid,
        per_cycle=[spend(1, tml), spend(1, oxygen), spend(1, ketoacid),
                   form(1, precursor), form(1, succinate), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_tmlhe", U)
tml = cell.stock(matrix, "trimethyllysine", U)
oxygen = cell.stock(matrix, "oxygen", U)
precursor = cell.stock(matrix, "hydroxytrimethyllysine_2s3s", U)
succinate = cell.stock(matrix, "succinate", U)
hydroxylase = TrimethyllysineHydroxylation(
    enzyme=active, tml=tml, oxygen=oxygen, ketoacid=alpha_ketoglutarate,
    precursor=precursor, succinate=succinate, gas=co2,
)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced import and metal loading at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume a 20 T lifetime, slow compared to conversion.")
parts: tuple[Component, ...] = (hydroxylase, supply, loss)
# Omit added TML by default. Oxygen provides one turnover equivalent.
start: dict[Stock, Quantity] = {
    active: 1 * U, tml: 0 * U, oxygen: 1 * U, precursor: 0 * U, succinate: 0 * U,
}


# TMLHE (UniProt Q9NVH6, RHEA:14181) supplies the matrix pool read by
# TrimethyllysineHydroxylation.
# Combine matrix entry and maturation into one effective transit. Direct one chain to the
# free pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TMLHE", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
