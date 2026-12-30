"""For a Rab5-positive FHF cargo pulse vary free FHIP1B. Compare
motor delivery with KIF1C-dependent integrin return. Count a dimer
of HOOK3, one FHIP1B and one FTS per assembled adaptor, with one
KIF1C dimer retained from activation until delivery. Loaded also
holds cargo and one dynein and dynactin. Omit motor geometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, spend, form, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l09_aktip import fts, FhipSelection, HookCommitment
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_fhf import HookLoading, cargo, arrived, dynein, dynactin, atp_c, adp_c
from runs.contributions.l12_kif1c import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HookThreeLoading(HookLoading):
    source = (
        "Q8N612 PDB 8QAT and doi:10.1038/s41594-024-01418-z human "
        "FTS:HOOK3:FHIP1B 1:2:1 assembly and KIF1C-assisted dynein "
        "activation. Select a preloaded Rab5-positive cargo pulse "
        "compatible with either FHF. Apply the FHIP1A unit encounter "
        "to the KIF1C-bound subset. No independent Rab supply."
    )


class MotorRelease(Component):
    source = (
        "Assume one KIF1C dimer binds as an activator and remains "
        "through transport. Borrow 1 T unit encounter, 2 T dwell and "
        "FHF one ATP equivalent per dynein trip. Water buffered, no "
        "independent kinesin stepping or rate advantage inferred."
    )
    free: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    traveling: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * free * kinesin,
                 per_cycle=[move(1, free, primed), spend(1, kinesin)])
    leave = cycle(rate=release * primed, per_cycle=[move(1, primed, free), form(1, kinesin)])
    arrive = cycle(rate=transit * traveling * atp,
                   per_cycle=[move(1, traveling, destination), form(1, motor), form(1, scaffold),
                              form(1, free), form(1, kinesin), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


partner, pair, hook, adaptor, primed, traveling = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_fhip1b", "aktip_fhip1b", "available_hook3_dimer", "assembled_fhf_hook3",
        "kif1c_fhf_hook3", "kif1c_fhf_hook3_dynein_cargo",
    )
)
parts: tuple[Component, ...] = (
    FhipSelection(inhibitor=fts, partner=partner, bound=pair).named("aktip_select_fhip1b"),
    Access(pool=pair).named("aktip_fhip1b_access"),
    HookCommitment(core=pair, adaptor=hook, active=adaptor).named("aktip_recruit_hook3"),
    Access(pool=adaptor).named("free_fhf_hook3_access"),
    Access(pool=cargo).named("fhf_cargo_access"),
    HookThreeLoading(cargo=cargo, adaptor=primed, motor=dynein, scaffold=dynactin, occupied=traveling),
    MotorRelease(free=adaptor, kinesin=motor, primed=primed, traveling=traveling, destination=arrived,
                 motor=dynein, scaffold=dynactin, atp=atp_c, adp=adp_c, pi=phosphate_c).named("fhip1b_motorrelease"),
    Access(pool=partner).named("free_fhip1b_access"),
    synthesis(partner, 0 * U / T, source="Optional soluble FHIP1B supply."),
    *(degradation(s, 0.05 / T, source="Borrow FHIP1A 20 T free lifetime.") for s in (partner, adaptor)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# FHIP1B (UniProt Q8N612, GO:0070695) supplies the cytosol pool read by FhipSelection.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "FHIP1B", partner, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
