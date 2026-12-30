"""Conditional DERL2 extraction of the terminal HRD1 and AUP1 tagging intermediate."""

# Human Complex Portal CPX-8782, VCP P55072 x6 and DERL2 Q9GZP9 x4. Composition inferred by
# paralogy with CPX-8570.
# Human DERL2 associates with the SEL1L and HRD1 machinery and VCP (PMID 16186509). It
# participates in glycoprotein ER quality control (PMID 16449189). Human ER quality-control
# studies support AUP1 recruitment of the ubiquitin carrier UBE2G2 (PMC8699718). Consider a
# tagged ER glycoprotein still associated with HRD1 and AUP1. Retention of both partners until
# extraction and release of both at completion would be assumptions.
# Human CPX-137 and EM evidence in PMC1761865 support one UFD1 and NPLOC4 heterodimer per VCP
# hexamer. Simultaneous use by the docked motor and the binding order are hypotheses. The
# motor already includes six VCP chains. Reserve only the adaptor pair from the other pathway.
# Use only the final stage with four ubiquitin equivalents. This pool can also receive clients
# from other HRD1 routes. No individual lectin history is implied. Both the original
# extraction and this route release one HRD1 unit and one AUP1 on successful transfer. While
# engaged, keep those two partners with the client. Restore the same final stage on escape.
# Keep the four tags implicit in the common proteasome delivery pool.
# The original alternative can consume only a free client. Each occupied unit holds one
# client, one docked motor and one adaptor pair. The occupied motor cannot also dissociate
# into an unloaded hexamer and a membrane tetramer.
# Use the illustrative extraction scale of l09_membralin. Charge one pooled ATP equivalent
# only at completion, with water buffered and repeated hydrolysis unresolved. At 1 U ATP
# before allocation the conditional chance of extraction before immediate escape is 0.666667.
# All coefficients are assumed. Derlin and client inputs are conditional.

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_ube2g2 as cargo
from runs.contributions.bl_cpx_8782 import docked
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ufd1 import pair
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Extraction(Component):
    source = (
        "CPX-8782 and CPX-137. Assumed concerted recruitment at unit-pool "
        "encounter scales. Return one intact motor and adaptor pair. No second tag "
        "or second extraction cost is assigned to this route."
    )
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hrd1: Stock = reads_amount(U)
    aup1: Stock = reads_amount(U)
    on = parameter(0.25 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    work = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=on * motor * adaptor * tagged,
        per_cycle=[spend(1, motor), spend(1, adaptor), move(1, tagged, held)],
        publish_extent=True,
    )
    escape = cycle(
        rate=off * held,
        per_cycle=[move(1, held, tagged), form(1, motor), form(1, adaptor)],
    )
    extract = cycle(
        rate=work * held * atp,
        per_cycle=[
            move(1, held, product), form(1, motor), form(1, adaptor),
            form(1, hrd1), form(1, aup1),
            move(1, atp, adp), form(1, pi),
        ],
        publish_extent=True,
    )


tagged = cargo.stages[4]
held = cell.stock(cytosol, "extraction_derl2_client_bound", U)
parts = (
    Extraction(
        motor=docked, adaptor=pair, tagged=tagged, held=held,
        product=cargo.extracted, atp=atp_c, adp=adp_c, pi=phosphate_c,
        hrd1=cargo.active, aup1=cargo.aup1,
    ).named("extraction_derl2_service"),
    Access(pool=docked).named("extraction_derl2_docked_access"),
    Access(pool=tagged).named("extraction_derl2_tagged_access"),
    Access(pool=held).named("extraction_derl2_held_access"),
)
start = {held: 0 * U}
