"""Link the CRYL1 pentose pulse to RPEL1 through free xylitol.

At matched L-gulonate, compare D-xylulose 5-phosphate supply at two
active DCXR abundances. One pentose crosses each step with NADPH
oxidation, NAD reduction and ATP conversion to ADP in that order.
Separate free L and D isomers. Restrict to net forward initial flux
at low product in a cytosolic glucuronate pathway context.

At matched xylitol compare fructose delivery to KHK with increasing
AKR1B1 product. Both alcohols share SORD capacity. Each oxidation
consumes one NAD+ and conserves the corresponding sugar backbone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.bridge_supply import assemble_supply
from runs.contributions.l02_akr1b1 import sorbitol
from runs.contributions.l02_rpel1 import xylulose as x5p
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_cryl1 import xylulose
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_khk import fructose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PentoseConversion(Component):
    source = (
        "Q7Z4W1, R-HSA-5661240. PMID 11882650 at pH 7.0, 25 C: apparent "
        "Km 0.21 mM L-xylulose and 0.002 mM NADPH. Assume 0.1 mM/U "
        "locally and separable saturation, 1/T maximum per active site. "
        "R-HSA-5662471 and R-HSA-5662466 for SORD and XYLB. Assume "
        "1/T per site at unit XYLB inputs, buffered Mg and protons. "
        "Q00796, R-HSA-5652195, PMID 12962626 human SORD apparent "
        "Km 1.5 mM sorbitol and 225 µM NAD+, assay pH unspecified here. "
        "Borrow KHK scale of 1 mM/U for hexoses and assume the same "
        "scale for NAD+. PMID 3365415 supports xylitol as an alternative. "
        "Assume 1 U xylitol half-response, shared NAD saturation and "
        "equal limiting turnover of 1/T per zinc-loaded site. Track active "
        "sites in assembled tetramers for DCXR and SORD."
    )
    reductase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    polyol: Stock = reads_amount(U)
    hexitol: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    km = parameter(2.1 * U)
    kp = parameter(0.02 * U)
    maximum = parameter(1 / T, nonnegative=True)
    oxidation = parameter(1 / T, nonnegative=True)
    ks = parameter(1.5 * U)
    kn = parameter(0.225 * U)
    kx = parameter(1 * U)
    _capacity = oxidation * oxidase * acceptor / (kn + acceptor)
    _available = _capacity / (1 + polyol / kx + hexitol / ks)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=maximum * reductase * left / (km + left) * donor / (kp + donor),
                   per_cycle=[move(1, left, polyol), move(1, donor, spent)], publish_extent=True)
    oxidize = cycle(rate=_available * polyol / kx,
                    per_cycle=[move(1, polyol, right), move(1, acceptor, reduced)], publish_extent=True)
    fructose_supply = cycle(
        rate=_available * hexitol / ks,
        per_cycle=[move(1, hexitol, hexose), move(1, acceptor, reduced)], publish_extent=True,
    )
    trap = cycle(rate=phosphorylation * kinase * right * atp,
                 per_cycle=[move(1, right, pentose), move(1, atp, adp)], publish_extent=True)


dcxr, sord, xylb, xylitol, d_xylulose = (
    cell.stock(cytosol, name, U) for name in (
        "active_dcxr_sites", "active_sord_sites", "active_xylb", "xylitol", "d_xylulose",
    )
)
route = PentoseConversion(
    reductase=dcxr, oxidase=sord, kinase=xylb, left=xylulose, polyol=xylitol,
    right=d_xylulose, pentose=x5p, donor=nadph, spent=nadp, acceptor=nad,
    reduced=nadh, atp=atp_c, adp=adp_c, hexitol=sorbitol, hexose=fructose,
)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (dcxr, sord, xylb) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply of one unit of active sites."),
        degradation(enzyme, 0.05 / T, source="Illustrative 20 T active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {dcxr: 1 * U, sord: 1 * U, xylb: 1 * U, xylitol: 0 * U, d_xylulose: 0 * U}


# XYLB (UniProt O75191, RHEA:10964) supplies the cytosol pool read by PentoseConversion.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_xylb = expression_sources.replace_supply(
    parts, "XYLB", xylb, route="rapid", existing_message=True,
)
parts = expression_birth_xylb.parts
start.update(expression_birth_xylb.start)


# Human DCXR, UniProtKB 2026_04 Q7Z4W1. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q7Z4W1, RHEA:17025, reviewed subunit annotation, PMID 11882650, PMID 15103634,
# PMID 15906319.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
dcxr_assembly, expression_birth = assemble_supply(
    parts, "DCXR", dcxr, cytosol, ((1, 1, 2), (2, 2, 4)),
    route="rapid", existing_message=True, shared=False,
    association=2 / (U * T), dissociation=0.01 / T,
    occupancy=1 / U, loss=0.01 / T,
    source="DCXR precursor loss is illustrative. UniProtKB Q7Z4W1 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
