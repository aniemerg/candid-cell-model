"""Conditional DERL3 extraction of the tagged single-glycan cohort."""

# Human Complex Portal CPX-8783, VCP P55072 x6 and DERL3 Q96Q80 x4. Composition inferred by
# paralogy with CPX-8570.
# Human DERL3 associates with EDEM1 and VCP in glycoprotein ER quality control (PMID
# 16449189). Consider a previously tagged, trimmed glycoprotein carrying a single N-glycan.
# The exact substrate preference of DERL3 is unresolved. Deliver the glycan with the chain.
# Cytosolic peptide N-glycanase action would be a separate subsequent event.
# Human CPX-137 and EM evidence in PMC1761865 support one UFD1 and NPLOC4 heterodimer per VCP
# hexamer. Simultaneous use by the docked motor and the binding order are hypotheses. The
# motor already includes six VCP chains. Reserve only the adaptor pair from the other pathway.
# The single glycan stays with the tagged chain through capture and release. Compete with the
# soluble VCP queue. Deliver the intact glycoprotein to the existing NGLY1 and ENGASE
# alternatives. No glycan is cleaved here. Prior trimming does not identify a particular EDEM
# paralog.
# The original alternative can consume only a free client. Each occupied unit holds one
# client, one docked motor and one adaptor pair. The occupied motor cannot also dissociate
# into an unloaded hexamer and a membrane tetramer.
# Use the illustrative extraction scale of l09_membralin. Charge one pooled ATP equivalent
# only at completion, with water buffered and repeated hydrolysis unresolved. At 1 U ATP
# before allocation the conditional chance of extraction before immediate escape is 0.666667.
# All coefficients are assumed. Derlin and client inputs are conditional.

from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_ngly1 as cargo
from runs.contributions.bl_cpx_8783 import docked
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ufd1 import pair
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Extraction(Component):
    source = (
        "CPX-8783 and CPX-137. Assumed concerted recruitment at unit-pool "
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
            move(1, atp, adp), form(1, pi),
        ],
        publish_extent=True,
    )


tagged = cargo.tagged
held = cell.stock(cytosol, "extraction_derl3_client_bound", U)
parts = (
    Extraction(
        motor=docked, adaptor=pair, tagged=tagged, held=held,
        product=cargo.unfolded, atp=atp_c, adp=adp_c, pi=phosphate_c,
    ).named("extraction_derl3_service"),
    Access(pool=docked).named("extraction_derl3_docked_access"),
    Access(pool=tagged).named("extraction_derl3_tagged_access"),
    Access(pool=held).named("extraction_derl3_held_access"),
)
start = {held: 0 * U}
