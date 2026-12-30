"""Two candidate lipid substrates share the EPHX2 phosphatase domain.

R03 P34913 row 243566 (EXP) and RHEA:16537 specify the (9S,10S)
10-hydroxy-9-(phosphonooxy)octadecanoate reaction. Treat its availability
as an optional pulse. No endogenous supply or competing diol fate is
inferred. Rows 243573-4 (IDA) support LPA hydrolysis. PMID 22217705,
in vitro soluble epoxide hydrolase assays including oleoyl LPA, reports
3-7 micromolar Km across LPA species. Borrow a saturable shape only.

Assume access to the cytosolic ER leaflet. Compare phospholipid supply
to l03_gpat3 at fixed oleoyl-CoA input while varying the competing pulse.
Both routes return phosphate to the shared cytosol. Ignore the separate
epoxide hydrolase reaction, buffer water and assume permissive metal.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_gpat3 import lpa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipidPhosphatase(Component):
    source = (
        "P34913 GO:0033885 and GO:0052642. Assume rapid competition, "
        "equal effective affinities and 1/T turnover at saturation. Use "
        "half the initial LPA amount as an illustrative occupancy scale. "
        "Share LPA above a synthetic 2/T mobilization ceiling."
    )
    active: Stock = reads_amount(U)
    lpa: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_lpa = parameter(0.5 * U, within=(0.001, 1000))
    half_diol = parameter(0.5 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(lpa, capacity=ceiling * lpa, grant=proportional)
    capacity = turnover * active / (1 + lpa / half_lpa + substrate / half_diol)
    dephosphorylate = cycle(
        rate=capacity * substrate / half_diol,
        per_cycle=[spend(1, substrate), form(1, diol), form(1, phosphate)],
        publish_extent=True,
    )
    cleave = cycle(
        rate=capacity * lpa / half_lpa,
        per_cycle=[spend(1, lpa), form(1, mono), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ephx2", U)
substrate = cell.stock(cytosol, "ss_10_hydroxy_9_phosphonooxy_octadecanoate", U)
diol = cell.stock(cytosol, "ss_9_10_dihydroxyoctadecanoate", U)
mono = cell.stock(cytosol, "er_1_oleoylglycerol", U)
hydrolysis = LipidPhosphatase(
    active=active, lpa=lpa, substrate=substrate, mono=mono, diol=diol, phosphate=phosphate_c,
)
# EPHX2 forms a 2-chain enzyme. Mature EPHX2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ephx2_assembly = homomer(
    "EPHX2", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P34913 (EPHX2), RHEA:19037. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(ephx2_assembly.chain, 0.01 * U / T, source="Assume steady delivery balancing 0.2 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative GPAT3 lifetime of 20 T.")
# LIPE in l01_lipe and the transacylase in l10_pnpla2_transacylase both spend
# this monoacylglycerol, so its one allocation policy lives here with the owner.
# The 2/T ceiling is borrowed from the LPA policy above and is synthetic.
parts: tuple[Component, ...] = (
    hydrolysis, supply, loss,
    Access(pool=mono).named("l10_er_oleoylglycerol_access"),
)
start: dict[Stock, Quantity] = {active: 0.2 * U, substrate: 0 * U, diol: 0 * U, mono: 0 * U}


# EPHX2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "EPHX2", ephx2_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *ephx2_assembly.parts)
start.update(ephx2_assembly.start)
