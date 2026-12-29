"""Q9UK97. PMID 27197753 reports direct PPARgamma interaction
and F-box-dependent ubiquitination, with turnover in 3T3-L1 adipocytes.
Transfer to the conditional human adipocyte ELOVL3 model. Expose only
unmodified receptor after promoter release, pooling nuclear exchange
with access to cytosolic FBXO9. Preserve vacant promoter equivalents.
Sum active, SUMO-marked and vacant for promoter balance. Only receptor
leaves for tagging. Hepatic ELOVL3 promoter is independent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import ScfAssembly, core, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_pparg import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rebinding(InhibitorBinding):
    source = (
        "One PPARgamma2 per effective promoter. Assume 0.5/T escape "
        "and slow reentry at 1/(U T) as for SCF assembly. Include all "
        "other transcriptional partners implicitly."
    )


adaptor, ligase, mobile, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_fbxo9", "scf_fbxo9", "mobile_pparg2", "scf_fbxo9_pparg2",
        "tagged_pparg2", "proteasome_pparg2", "pparg2_peptide_equivalents",
    )
)
vacant = cell.stock(nucleus, "adipocyte_elovl3_vacant", U)
# At 0.001 U promoter expect little rebinding. Borrow FEM1A
# 1/(U T) recognition and one package per committed receptor.
parts: tuple[Component, ...] = (
    Rebinding(inhibitor=mobile, partner=vacant, bound=active).named("pparg2_rebind"),
    ScfAssembly(core=core, receptor=adaptor, active=ligase).named("assemble_fbxo9"),
    Recognition(free=ligase, client=mobile, complexed=held, donor=donor, tagged=tagged).named("fbxo9_pparg2"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_pparg2"),
    Process(bound=busy, free=free, products=products).named("process_pparg2"),
    *(Access(pool=s).named("fbxo9_" + key + "_access") for s, key in (
        (active, "promoter"), (mobile, "mobile"), (held, "bound"), (ligase, "assembled"), (adaptor, "free"),
    )),
    synthesis(adaptor, 0 * U / T, source="Conditional adipocyte FBXO9 pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow free F-box receptor 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, vacant)}
