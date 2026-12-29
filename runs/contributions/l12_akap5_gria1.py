"""P24588. PMID 23100425, mouse hippocampus. AKAP150-anchored
calcineurin limits calcium-permeable AMPAR retention and GluA1 S845
phosphorylation. Apply to the optional human GluA1 homomer cohort.
Assume one regulatory phosphate sufficient per tetramer, PSD scaffold
permissive and PKA accessible. Lump dephosphorylation and rapid
retrieval into one event. Exclude constitutive uptake of the marked
subset until dephosphorylation. Compare early PRRT1 occupancy and
calcium entry with fixed PKA and varying anchored enzyme activation.
Add marked to surface tetramers and phosphate inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l08_gria1 as ampa
from runs.contributions.l02_akap5 import anchored
from runs.contributions.l03_pkig import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RegulatedReturn(Component):
    source = __doc__
    surface: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    # Match l02_akap5 reporter transfer scales at unit inputs, allow
    # twice the unit marking rate for competition with basal retrieval.
    limit = parameter(2 / T, nonnegative=True)
    access = share(surface, capacity=limit * surface, grant=proportional)
    write = parameter(1 / (U * U * T), nonnegative=True)
    remove = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=write * kinase * surface * atp,
                  per_cycle=[move(1, surface, marked), move(1, atp, adp)])
    retrieve = cycle(rate=remove * enzyme * marked,
                     per_cycle=[move(1, marked, internal), form(1, pi)], publish_extent=True)
    # Preserve original GluA1 ion flux per marked receptor. Resolve
    # trafficking effects only, holding open probability unchanged.
    _gate = ligand / (ampa.channel.midpoint + ligand)
    na = flow(source=na_out, target=na_in,
              rate=ampa.channel.sodium * marked * _gate * na_out, publish_total=True)
    ca = flow(source=ca_out, target=ca_in,
              rate=ampa.channel.calcium * marked * _gate * (1 + _gate) * ca_out, publish_total=True)


marked = cell.stock(cytosol, "surface_gria1_ps845", U)
parts: tuple[Component, ...] = (
    RegulatedReturn(surface=ampa.surface, marked=marked, internal=ampa.internal,
                    kinase=active, enzyme=anchored, atp=atp_c, adp=adp_c, pi=phosphate_c,
                    ligand=ampa.outside, ca_in=ampa.calcium, ca_out=ampa.bath,
                    na_in=ampa.sodium_in, na_out=ampa.sodium_out),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
