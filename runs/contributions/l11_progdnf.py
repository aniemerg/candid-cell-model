"""Compare shared Golgi FURIN availability and receiving RET activation
with rising producer ER pro-GDNF. Count single-chain equivalents until
pairing, then two chains per dimer including each receiving receptor
complex. One held precursor retains one convertase. Every processed
chain yields one prodomain. Keep ligand delivery at the shared boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mmp11 import StromelysinMaturation, furin
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gdnf import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdnfProcessing(StromelysinMaturation):
    source = (
        "P39905 PMID 20739562 alpha precursor enriched in Golgi and "
        "pro-GDNF cleavage by several convertases. Choose FURIN and "
        "constitutive delivery. Assume signal removal at ER entry, "
        "borrow COPII export and MMP11 1 T unit capture and 2 T "
        "cleavage. Water and redox partners buffered."
    )


class GdnfPairing(Component):
    source = (
        "PMC6760901 mature dimer required for the modeled RET assembly. "
        "Count pairs upon completion of both cleavages without asserting "
        "when disulfides form. Assume fully folded chains, 1 T unit "
        "pairing including symmetry and a 2 T dispatch as for MMP11."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=pairing * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)],
                 publish_extent=True)


er, loaded, outbound, pro, held, mature, peptide, dimer = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_alpha_progdnf", "copii_alpha_progdnf", "outbound_alpha_progdnf", "golgi_alpha_progdnf",
        "furin_alpha_progdnf", "golgi_gdnf_chain", "alpha_gdnf_prodomain", "golgi_gdnf_dimer",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("progdnf_export"),
    GdnfProcessing(enzyme=furin, precursor=pro, held=held, mature=mature, peptide=peptide, turnover=0.5 / T),
    GdnfPairing(chain=mature, dimer=dimer),
    SurfaceDelivery(arrived=dimer, exposed=ligand).named("gdnf_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
