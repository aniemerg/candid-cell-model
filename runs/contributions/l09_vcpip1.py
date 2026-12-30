"""VCPIP1 on VCP frees ubiquitinated syntaxin 5 and displaces p47.

CPX-8132 (Complex Portal, ECO:0005547): a VCP (P55072) hexamer with
VCPIP1 (Q96JH7, VCIP135) of unresolved copy number. Its text says the
VCP-NSFL1C (p47) complex needs the VCPIP1 deubiquitinase for
post-mitotic Golgi cisternal regrowth and that forming VCP-VCPIP1
appears to dissociate VCP-NSFL1C. PMID 27404360 (human cells and
binding assays): syntaxin 5 is monoubiquitinated on K270 by HACE1 in
early mitosis, which weakens its binding to BET1 and strengthens its
binding to p47, and VCIP135 removes the ubiquitin in late mitosis for
Golgi reassembly. PMID 24163436 (human cells): VCIP135 needs membrane
association and p97 binding, and mitotic phosphorylation blocks both.
No rate or copy number is reported.

Mechanism. An optional cohort of monoubiquitinated STX5 docks the
VCP:p47 of l02_ubxn2b through p47. One VCPIP1 then removes the
ubiquitin. That step returns STX5 to the cycling pool of l11_gosr2
where it can pair with membrin and BET1, returns one free ubiquitin,
frees p47 and leaves VCP with VCPIP1, the complex of this entry. The
VCP:VCPIP1 pair then parts into the VCP motor of l09_vcp and free
VCPIP1. HACE1 is not built, so ubiquitinated STX5 is an input. The
VCPIP1 pool stands for the dephosphorylated, membrane-competent form.
Direct binding of VCPIP1 to an unloaded hexamer and the ATP used by
VCP in this step are not included.

Limiting parts and competitors. VCPIP1 and ubiquitinated STX5 start
empty, so the route is silent by default. With both supplied, VCP:p47
is the shared part: the same pool mobilises centrosomal Aurora A and
strips inhibitor-3 from PP1, so docked STX5 slows those until VCPIP1
turns it over. VCP held with VCPIP1 is withheld from every other
adaptor until it parts.

Compare early ER-Golgi SNARE priming in l11_gosr2 and Aurora A
mobilisation at equal ubiquitinated STX5 across VCPIP1. Implemented
without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_ubxn2b import bound47, p47
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_vcp import motor
from runs.contributions.l11_gosr2 import syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SyntaxinTrimming(Component):
    source = (
        "CPX-8132 text, PMID 27404360 and 24163436. Assumed, "
        "replaceable values on the scale of the l02_ubxn2b adaptor "
        "contacts: docking of ubiquitinated STX5 on VCP:p47 at "
        "1/(U T) with 1 T residence, deubiquitination at 1/(U T) "
        "of free VCPIP1 per docked unit, and 1 T residence of the "
        "VCP:VCPIP1 pair. One ubiquitin per STX5 as reported. "
        "Release of p47 at the trimming step follows the entry "
        "text and its timing is assumed. Water buffered."
    )
    marked: Stock = reads_amount(U)
    adaptor_motor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    ubiquitin: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * marked * adaptor_motor,
                 per_cycle=[move(1, marked, docked), spend(1, adaptor_motor)])
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, marked), form(1, adaptor_motor)])
    trim = cycle(rate=activity * docked * dub,
                 per_cycle=[move(1, docked, snare), move(1, dub, paired), form(1, ubiquitin),
                            form(1, adaptor)], publish_extent=True)
    separate = cycle(rate=parting * paired,
                     per_cycle=[move(1, paired, dub), form(1, motor)])


vcpip1, marked, docked, paired = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_vcpip1", "mitotic_ub_stx5", "ub_stx5_nsfl1c_vcp", "vcp_vcpip1",
))
parts: tuple[Component, ...] = (
    SyntaxinTrimming(marked=marked, adaptor_motor=bound47, docked=docked, dub=vcpip1,
                     snare=syntaxin, ubiquitin=ubiquitin, adaptor=p47, paired=paired,
                     motor=motor).named("l09b_vcpip1_stx5"),
    Access(pool=vcpip1).named("l09b_available_vcpip1_access"),
    synthesis(vcpip1, 0 * U / T, source="Optional VCPIP1 input. No Translation makes it yet."),
    degradation(vcpip1, 0.05 / T, source="Assume a 20 T free lifetime, protected on VCP."),
)
# Docked counts one STX5 with one ubiquitin, one p47 and one VCP hexamer.
# Paired counts one VCP hexamer and one VCPIP1. VCP:p47 keeps the policy in
# l02_p37_spi. Cycling STX5, free ubiquitin, p47 and the motor are only formed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# VCPIP1 (UniProt Q96JH7) supplies the cytosol pool read by SyntaxinTrimming.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_vcpip1 = measured_lifetime("VCPIP1", vcpip1)
parts = life_vcpip1.renew(parts)
start.update(life_vcpip1.start)
expression_birth = expression_sources.replace_supply(
    parts, "VCPIP1", life_vcpip1.arrival, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
