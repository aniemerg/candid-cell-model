"""Supplement the implicit SNAP background with a finite TGN adaptor pulse.

At equal AP5 cargo vary added SNAP coats. Compare free NSF and surface
SNARE reuse. Only free cis sets enter the original background reset.
The particle holds one coat, one NSF hexamer and one retrieval cis set.
A completed particle releases all three, with the set now ready.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap5 import cis, ready
from runs.contributions.l11_cog import nsf
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TgnParticle(Component):
    source = (
        "R-HSA-6814676, R-HSA-6814678. PMID 25906996 resolves four "
        "alpha SNAPs around a model SNARE bundle. Use one coat equivalent "
        "of four adaptors, an assumption for TGN stoichiometry. Lump "
        "assembly into a 1 T encounter at unit inputs and use the "
        "l11_cog effective single ATP round per set over 1 T at unit "
        "ATP. Allocate free cis to two unit demands and reserve engaged "
        "NSF against other compartments. Keep adaptor cohort stable."
    )
    coat: Stock = reads_amount(U)
    nsf: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cis_access = share(cis, capacity=ceiling * cis, grant=proportional)
    nsf_access = share(nsf, capacity=ceiling * nsf, grant=proportional)
    bind = cycle(rate=assembly * coat * nsf * cis,
                 per_cycle=[move(1, cis, particle), spend(1, coat), spend(1, nsf)])
    reset = cycle(rate=turnover * particle * atp,
                  per_cycle=[move(1, particle, ready), form(1, coat), form(1, nsf),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


coat = cell.stock(cytosol, "tgn_available_alpha_snap_coats", U)
particle = cell.stock(cytosol, "tgn_20s_disassembly_particle", U)
route = TgnParticle(coat=coat, nsf=nsf, cis=cis, particle=particle,
                    ready=ready, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(nsf, 0.05 * U / T, source="Effective NSF assembly balanced at 1 U free hexamers.")
loss = degradation(nsf, 0.05 / T, source="Assume 20 T free lifetime and protection in particles.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {coat: 0 * U, particle: 0 * U}
