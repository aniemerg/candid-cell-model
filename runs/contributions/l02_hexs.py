"""Membrane SM2 competes for lysosomal GM2 activator and supplies GalNAc.

P06865 RHEA:48276. PMID 11707436 supports recombinant human Hex S
(alpha-alpha) acting on SM2 with stimulation by GM2A and anionic
bis(monoacylglycero)phosphate in liposomes. Count active dimers
separately from Hex A (alpha-beta). P06865 lists 0.83 mM for a
fluorogenic GlcNAc substrate of Hex A (PMID 4346630). Neither that
assay nor the listed 1.11 mM Gb3Cer entry supplies a membrane SM2 Km.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_gm2a import carrier, released
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfoglycolipidCleavage(Component):
    source = (
        "Track only the GM2A-assisted fraction under permissive acidity, "
        "anionic lipid and buffered water. Assume rapid extraction with "
        "1/T hazard at unit GM2A and 1/T turnover per active dimer. "
        "Set illustrative half response at the 0.5 U GM2A preload."
    )
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(carrier, capacity=ceiling * carrier, grant=proportional)
    bind = cycle(rate=association * lipid * carrier,
                 per_cycle=[move(1, lipid, bound), spend(1, carrier)])
    cut = cycle(rate=turnover * active * bound / (half + bound),
                per_cycle=[move(1, bound, product), form(1, released), form(1, carrier)],
                publish_extent=True)


sm2 = cell.stock(lysosome, "membrane_sm2", U)
bound = cell.stock(lysosome, "gm2a_with_sm2", U)
sm3 = cell.stock(lysosome, "membrane_sm3", U)
active = cell.stock(lysosome, "active_hexs_alpha_dimer", U)
route = SulfoglycolipidCleavage(lipid=sm2, carrier=carrier, bound=bound, active=active,
                               product=sm3, released=released)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.01 * U / T, source="Illustrative minor pool at one tenth of Hex A."),
    degradation(active, 0.1 / T, source="Borrow Hex A 10 T lifetime."),
)
# With matched GM2 and SM2 pulses vary active Hex S and follow GM3 and
# GALK2 salvage. SM2 + bound + SM3 is fixed. Include bound in GM2A total.
start: dict[Stock, Quantity] = {sm2: 0 * U, bound: 0 * U, sm3: 0 * U, active: 0.1 * U}
