"""O60884. How does CHIP access alter maturation of immature CFTR?

PMC6692068 links DNAJA2 to Hsc70/Hsp70 and CHIP-mediated ERAD of
immature CFTR. Select a conditional competing branch, retaining the
DNAJA1-assisted maturation route. Assume membrane-associated DNAJA2,
cytosolic HSPA8 and mature STUB1/CHIP units. Permit return untagged
if CHIP does not commit the client. Count a precharged tag package
like l09_fem1a, then require VCP extraction. Glycan processing is
implicit before entry into the generic tagged proteasome queue.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dnaja1 import client
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_erad import extracted
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelTriage(Component):
    source = (
        "Match DNAJA1 encounter. Assume unit hazard of stimulated "
        "hydrolysis at 1 U ATP and of tagging at unit CHIP and donor. "
        "Assume 2 T escape after hydrolysis. No hepatic half-life "
        "transfer to this epithelial cohort."
    )
    helper: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    stimulate = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * helper * hsc * substrate,
                 per_cycle=[move(1, substrate, loaded), spend(1, helper), spend(1, hsc)])
    load = cycle(rate=stimulate * loaded * atp,
                 per_cycle=[move(1, loaded, waiting), spend(1, atp), form(1, helper), form(1, pi)])
    retry = cycle(rate=escape * waiting,
                  per_cycle=[move(1, waiting, substrate), form(1, hsc), form(1, adp)])
    tag = cycle(rate=transfer * waiting * ligase * package,
                per_cycle=[move(1, waiting, tagged), spend(1, package), form(1, hsc), form(1, adp)],
                publish_extent=True)


helper, ligase, loaded, waiting, tagged, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_available_dnaja2", "active_stub1", "dnaja2_hspa8_cftr", "hspa8_adp_cftr", "er_chip_ub_cftr", "vcp_cftr",
))
parts: tuple[Component, ...] = (
    *(Access(pool=s).named("dnaja2_access_" + label)
      for s, label in ((helper, "sites"), (waiting, "loaded"))),
    ChannelTriage(helper=helper, hsc=hspa8, substrate=client, loaded=loaded, waiting=waiting,
                  ligase=ligase, package=donor, tagged=tagged, atp=atp_c, adp=adp_c, pi=phosphate_c),
    ExtractionQueue(available=motor, tagged=tagged, engaged=held, extracted=extracted,
                    atp=atp_c, adp=adp_c).named("extract_chip_cftr"),
    *(part for protein in (helper, ligase) for part in (
        synthesis(protein, 0 * U / T, source="Optional epithelial input."),
        degradation(protein, 0.05 / T, source="Assume DNAJA1 free lifetime."),
    )),
)
# Compare CFTR export and VCP demand at fixed immature input.
# Loaded and waiting retain HSPA8. Only waiting retains ADP.
# Include cumulative extraction in the pre-merge CFTR balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_dnaja2 = measured_lifetime("DNAJA2", helper)
parts = life_dnaja2.renew(parts)
start.update(life_dnaja2.start)
