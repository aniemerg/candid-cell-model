"""R-HSA-8866546. PMID 16901789 supports RMA1, Derlin-1 and
Ubc6e. Select RNF5 among alternatives. Test a conditional fraction
of newly made normal CFTR exposed to early quality control. The
shared immature pool approximates last-stage folding. No variant
or nascent chain length inference. Compare DNAJA1 maturation and
JAMP tagging at matched RNF5. Count each stage in CFTR, RNF5 and
DERL1 totals, its index in Ub. After release follow ERAD jointly
with CHIP clients. Hepatocyte totals cannot set this fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dnaja2 import client, motor, atp_c, adp_c, extracted
from runs.contributions.l09_jkamp import ligase
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2g2 import Aup1Recruitment, MembraneTransfer, E2Exchange, loaded, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelSelection(Aup1Recruitment):
    source = (
        "Borrow HRD1 1 T unit capture and 2 T residence. Interpret "
        "last step as 1 T release of tagged membrane substrate to "
        "the VCP queue. Extraction occurs only in that queue."
    )


class UbcSixTransfer(MembraneTransfer):
    source = (
        "First transfer matches Reactome one Ub. Assume three "
        "additional transfers before release as in HRD1, 1/(U T) "
        "each. UBE2J1 reuse for extension is a proxy."
    )


derlin, idle, charged, tagged, engaged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_derl1", "er_ube2j1", "er_ube2j1_ub", "rnf5_tagged_cftr", "vcp_rnf5_cftr",
))
stages = tuple(cell.stock(cytosol, f"rnf5_derl1_cftr_ub{i}", U) for i in range(5))
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2j1"),
    ChannelSelection(adaptor=derlin, ligase=ligase, substrate=client, held=stages[0],
                     finished=stages[-1], released=tagged),
    *(UbcSixTransfer(client=stages[i], product=stages[i+1], charged=charged, idle=idle)
      .named(f"ube2j1_cftr_{i+1}") for i in range(4)),
    ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=extracted,
                    atp=atp_c, adp=adp_c).named("extract_rnf5_cftr"),
    *(Access(pool=s).named("rnf5_" + label + "_access") for s, label in (
        (derlin, "derl1"), (idle, "ube2j1"), (charged, "charged"), (ligase, "ligase"),
        (stages[0], "held"),
    )),
    *(synthesis(s, 0 * U / T, source="Optional ER recruitment.") for s in (derlin, idle)),
    *(degradation(s, 0.1 / T, source="Borrow free UBE2G2 lifetime.") for s in (derlin, idle)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *stages)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ube2j1 = measured_lifetime("UBE2J1", idle)
parts = life_ube2j1.renew(parts)
start.update(life_ube2j1.start)
