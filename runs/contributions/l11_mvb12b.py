"""Test MVB12B availability against MVB12A and UBAP1 assembly.

Vary free MVB12B loss and compare VPS37B capture and UBAP1-mediated
cargo handoff. Count one of each chain in each completed ESCRT-I.
No direct assignment of a particular receptor to this variant.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_mvb12a import MvbAssembly, client
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps37c import free_b, vps28, Vps28Commitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PartnerCapture(Vps28Commitment):
    source = (
        "Q9H7P6 PMID 18005716 human ESCRT-I. Select VPS37B with "
        "MVB12B, reserving one each before VPS28. Use MVB12A "
        "1/(U T) encounters as effective assembly, no ordering claim."
    )


class VariantAssembly(MvbAssembly):
    source = (
        "PMID 20654576. Assume protected MVB12B within committed "
        "sets and one TSG101 binding with MVB12A 4 T residence."
    )


free, pair, trio, assembled = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_mvb12b", "vps37b_mvb12b_sets", "mvb12b_vps28_vps37b", "mvb12b_escrt_i"))
parts: tuple[Component, ...] = (
    Access(pool=free_b).named("vps37b_mvb12_choice"),
    Access(pool=free).named("mvb12b_capture_or_loss"),
    PartnerCapture(core=free, adaptor=free_b, active=pair).named("mvb12b_vps37b"),
    PartnerCapture(core=vps28, adaptor=pair, active=trio).named("vps28_mvb12b"),
    VariantAssembly(tsg=client, partners=trio, assembled=assembled).named("mvb12b_variantassembly"),
    synthesis(free, 0 * U / T, source="Optional MVB12B pulse."),
    degradation(free, 0.2 / T, source=(
        "PMID 20654576 instability in COS-7 cells. Assume 5 T free lifetime "
        "absorbing modification and disposal without explicit ubiquitin use."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# MVB12B (UniProt Q9H7P6, GO:0000813) supplies the cytosol pool read by PartnerCapture.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "MVB12B", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
