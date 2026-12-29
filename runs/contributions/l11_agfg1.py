"""Optional surface cis-VAMP7 pulse upstream of BLOC-3 trafficking.

Compare endosomal ready VAMP7 and pigment cargo delivery with AGFG1
capture off. Count one VAMP7 in surface, bound, coated and internal on
top of existing VAMP7 balances. Each also retains one partner set until
NSF releases it. Bound and coated contain AGFG1, only coated holds lattice.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_bloc3 import ready
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VAMP7Return(Component):
    source = (
        "R-HSA-8863718 and PMID 18775314 support Hrb recognition of "
        "the VAMP7 longin domain exposed in cis complexes. Assume "
        "committed recognition, one stable Hrb per set and access to "
        "the AP1B mobile clathrin pool. Assume endosomal release feeds "
        "the BLOC-3 pool in a compatible cell. Use 1 T unit binding "
        "and transit times, folding scission and uncoating into transit. "
        "Use one effective ATP per NSF reset as in l11_cog."
    )
    surface: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    nsf: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    disassembly = parameter(1 / (U * U * T), nonnegative=True)
    recognize = cycle(rate=capture * surface * adaptor,
                      per_cycle=[move(1, surface, bound), spend(1, adaptor)])
    coat = cycle(rate=assembly * bound * lattice,
                 per_cycle=[move(1, bound, coated), spend(1, lattice)])
    uptake = cycle(rate=transit * coated,
                   per_cycle=[move(1, coated, internal), form(1, adaptor), form(1, lattice)])
    reset = cycle(rate=disassembly * internal * nsf * atp,
                  per_cycle=[move(1, internal, ready), form(1, partners),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


adaptor = cell.stock(cytosol, "available_agfg1", U)
surface, bound, coated, internal, partners = (
    cell.stock(cytosol, "vamp7_" + state, U)
    for state in ("surface_cis", "agfg1_bound", "clathrin_coated", "endosome_cis", "released_partners")
)
route = VAMP7Return(surface=surface, adaptor=adaptor, bound=bound, lattice=lattice,
                    coated=coated, internal=internal, ready=ready, partners=partners,
                    nsf=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    adaptor: 1 * U, surface: 0 * U, bound: 0 * U, coated: 0 * U, internal: 0 * U, partners: 0 * U,
}
