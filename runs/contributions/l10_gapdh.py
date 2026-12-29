"""Two-step glycolytic ATP production from the existing triose pulse.

GAPDH competes with lactate oxidation for NAD+, returning NADH to LDH.
PGK competes with PKLR and exchange for cytosolic ADP. Track GAP, 1,3-BPG
and 3-PG as one triose each. One Pi is first captured then transferred
to ADP per completed pair. Buffer H+ and Mg. No substrate channeling.

MAR04373. UW Eau Claire Chem454 lecture 3 Table 16.3 steps 6 and 7
gives standard transformed energies +6.3 and -18.8 kJ/mol. Using
exp(-delta G°'/RT) at 298 K gives roughly 0.079/M and 1970. Assume
1 mM/U so [BPG][NADH]/([GAP][Pi][NAD+]) at balance is 0.000079/U.
Do not interpret as an intracellular ratio. A shared denominator
bounds reverse demand even when bulk BPG and NADH are high.

Human PGK study PMCID PMC8685715 motivates a separate monomeric enzyme
with nucleotide and phosphoglycerate binding sites. Preserve the intermediate
so lack of ADP can delay ATP formation even after NADH appears. No cellular
concentrations inferred. All rates and initial quantities are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_fbp2 import gap
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrioseOxidation(Component):
    source = (
        "R03 P04406 GO:0004365 EXP 120067 and 120070. Assume half-saturation "
        "by NAD at 0.5 U, linear Pi and triose dependence and up to 1/T triose "
        "turnover at unit Pi and GAPDH. Use l12_impdh1 NAD+ allocation and limit Pi to 2/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    pi_access = share(pi, capacity=limit * pi, grant=proportional)
    equilibrium = parameter(0.000079 / U, within=(0.000001, 1))
    _forward = substrate * pi * oxidized
    _back = intermediate * reduced / equilibrium
    _load = oxidized + half + (_forward + _back) / (1 * U * U)
    oxidize = cycle(
        rate=activity * enzyme * _forward / _load,
        per_cycle=[spend(1, substrate), spend(1, pi), spend(1, oxidized),
                   form(1, intermediate), form(1, reduced)],
        publish_extent=True,
    )
    recover = cycle(
        rate=activity * enzyme * _back / _load,
        per_cycle=[spend(1, intermediate), spend(1, reduced),
                   form(1, substrate), form(1, pi), form(1, oxidized)],
        publish_extent=True,
    )


class GlycolyticPGK(Component):
    source = "PMCID PMC8685715. Approximate unsaturated turnover with 1 T wait at unit PGK1 and ADP."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    equilibrium = parameter(1970, within=(1, 100000))
    restore = cycle(
        rate=activity * enzyme * product * atp / equilibrium,
        per_cycle=[spend(1, product), spend(1, atp), form(1, donor), form(1, adp)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=activity * enzyme * donor * adp,
        per_cycle=[spend(1, donor), spend(1, adp), form(1, product), form(1, atp)],
        publish_extent=True,
    )


gapdh = cell.stock(cytosol, "active_gapdh", U)
pgk1 = cell.stock(cytosol, "active_pgk1", U)
bpg = cell.stock(cytosol, "bisphosphoglycerate_1_3", U)
pg3 = cell.stock(cytosol, "phosphoglycerate_3", U)
oxidation = TrioseOxidation(
    enzyme=gapdh, substrate=gap, pi=phosphate_c, oxidized=nad, reduced=nadh, intermediate=bpg,
)
kinase = GlycolyticPGK(enzyme=pgk1, donor=bpg, product=pg3, adp=adp_c, atp=atp_c)
parts: tuple[Component, ...] = (
    oxidation, kinase,
    *(part for enzyme in (gapdh, pgk1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply of mature enzyme."),
        degradation(enzyme, 0.05 / T, source="Mean lifetime assumed 20 T, slow relative to pulse."),
    )),
)
# Products count only newly processed triose.
start: dict[Stock, Quantity] = {gapdh: 1 * U, pgk1: 1 * U, bpg: 0 * U, pg3: 0 * U}
