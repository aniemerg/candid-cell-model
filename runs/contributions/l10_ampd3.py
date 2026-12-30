"""Q01432 RHEA:14777, conditional erythroid AMP deamination.

PMID 9862426 human erythrocyte lysates: at 1 mM AMP and 2-3 mM
Pi, adding 2-5 mM IMP accelerated AMP loss two- to threefold.
Borrow this behavior for AMPD3, with 1 mM/U for these three substrates
and effectors. A 1 U Pi scale and 0.5 U relief scale give a 2.33-fold
gain at 2.5 U Pi and 2 U IMP. These are illustrative response scales.
Hepatocyte total copies do not set erythroid active abundance. IMP
use by NT5C2 can weaken relief. Count a purine in AMP or IMP and
one ammonium released per AMP consumed.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErythroidAmpDrain(Component):
    source = (
        "Assume AMP half response 1 U, maximal 1/T as for AMPD1, "
        "and rapid product protection from phosphate inhibition. "
        "No net Pi consumption. Buffer protons and water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    _protected = 1 + product / (0.5 * U)
    deaminate = cycle(
        rate=maximum * enzyme * substrate / (1 * U + substrate)
             * _protected / (_protected + pi / (1 * U)),
        per_cycle=[move(1, substrate, product), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ampd3", U)
# AMPD3 forms a 4-chain enzyme. Mature AMPD3 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ampd3_assembly = homomer(
    "AMPD3", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q01432 (AMPD3), RHEA:14777. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    ErythroidAmpDrain(enzyme=active, substrate=amp, product=imp, pi=phosphate_c, nitrogen=ammonium),
    synthesis(ampd3_assembly.chain, 0 * U / T, source="Optional mature erythroid pulse without new synthesis."),
    degradation(active, 0.05 / T, source="Assumed 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *ampd3_assembly.parts)
start.update(ampd3_assembly.start)
