"""A2VDJ0 isoform 1, PMID 23690469. Conditional human thymocyte
context. Restrict withdrawal to Wnt-occupied doubly marked LRP6
before Axin recruitment. Compare mobile Axin and GRB10 engagement.
Retain ligand and two phosphate equivalents through delivery and
in the terminal fragment count. No free phosphate release assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_cdk14 import double
from runs.contributions.l09_annular import proteases, lysosome
from runs.contributions.l09_mgrn1 import EndosomeDelivery, tagged, lys
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActivatedWithdrawal(Component):
    source = (
        "Assume membrane TMEM131L supports uptake without consumption "
        "in 1 T at unit regulator to compete with Axin capture. Lump "
        "vesicle sorting before the MGRN1-sensitive delivery step. "
        "Assume 1 T cleavage at unit bulk lysosomal protease activity, "
        "upstream of any terminal amino acid liberation."
    )
    regulator: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    digestion = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=capture * regulator * receptor, per_cycle=[move(1, receptor, internal)])
    digest = cycle(rate=digestion * enzyme * delivered,
                   per_cycle=[move(1, delivered, fragments)], publish_extent=True)


regulator = cell.stock(cytosol, "surface_tmem131l_iso1", U)
internal = cell.stock(cytosol, "endosomal_dual_wnt_lrp6", U)
delivered = cell.stock(lysosome, "delivered_dual_wnt_lrp6", U)
fragments = cell.stock(lysosome, "dual_wnt_lrp6_fragments", U)
parts: tuple[Component, ...] = (
    ActivatedWithdrawal(regulator=regulator, receptor=double, internal=internal,
                        delivered=delivered, enzyme=proteases, fragments=fragments),
    EndosomeDelivery(signal=tagged, cargo=internal, ready=lys.ready,
                     spent=lys.spent, delivered=delivered).named("deliver_active_lrp6"),
    synthesis(regulator, 0 * U / T, source="Optional membrane isoform pulse."),
    degradation(regulator, 0.1 / T, source="Assume 10 T persistence beyond uptake."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (regulator, internal, delivered, fragments)}
