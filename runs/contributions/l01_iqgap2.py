"""Resolve single-site RAC1 capture versus CDC42-dependent dimer assembly.

Q13576. PMC5014685 reports a 2:4 IQGAP2 GRD:CDC42-GTP structure and
single-site RAC1-GTP binding. Extrapolate to full-length accessible
scaffold in a lipid-permissive pulse. Assume primary-site binding first,
then reversible pairing and two equivalent bridging sites. Omit mixed
dimers and nucleotide turnover until release. No GAP activity assigned.

Compare parvin-PIX outputs and free CDC42 for PAR recruitment when RAC1
varies. Count two scaffolds and two, three or four bound CDC42 per dimer.
Every bound GTPase retains GTP. Human hepatocyte totals (PMID 35579278,
1.69 million copies per cell) and half-lives (PMID 29449567, 211–224 h)
do not resolve accessible U or T. Hold total scaffold fixed in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_armus import rac
from runs.contributions.l11_fgd5 import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GrdAssembly(Component):
    source = (
        "Use equal assumed 1 T encounters at unit inputs, halving "
        "self-pair encounters to count unordered pairs. Assume 2 T "
        "per-site residence and 2/T competing access. Bridging clients "
        "must leave before dimer separation."
    )
    scaffold: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    cdc: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    catch_r = cycle(rate=bind * scaffold * rac, per_cycle=[move(1, scaffold, r), spend(1, rac)])
    free_r = cycle(rate=off * r, per_cycle=[move(1, r, scaffold), form(1, rac)])
    catch_c = cycle(rate=bind * scaffold * cdc, per_cycle=[move(1, scaffold, c), spend(1, cdc)])
    free_c = cycle(rate=off * c, per_cycle=[move(1, c, scaffold), form(1, cdc)])
    pair = cycle(rate=0.5 * bind * c * c, per_cycle=[spend(2, c), form(1, two)])
    split = cycle(rate=off * two, per_cycle=[spend(1, two), form(2, c)])
    first = cycle(rate=2 * bind * two * cdc, per_cycle=[move(1, two, three), spend(1, cdc)])
    second = cycle(rate=bind * three * cdc, per_cycle=[move(1, three, four), spend(1, cdc)])
    lose_one = cycle(rate=2 * off * four, per_cycle=[move(1, four, three), form(1, cdc)])
    lose_last = cycle(rate=off * three, per_cycle=[move(1, three, two), form(1, cdc)])


scaffold, r, c, two, three, four = (cell.stock(cytosol, name, U) for name in (
    "accessible_iqgap2", "iqgap2_rac", "iqgap2_cdc42", "iqgap2_pair_2cdc42",
    "iqgap2_pair_3cdc42", "iqgap2_pair_4cdc42",
))
parts: tuple[Component, ...] = (
    GrdAssembly(scaffold=scaffold, rac=rac, cdc=gtp, r=r, c=c, two=two, three=three, four=four),
    *(Access(pool=s).named("share_" + s.key.replace(".", "_")) for s in (scaffold, c, two, three)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, r, c, two, three, four)}
