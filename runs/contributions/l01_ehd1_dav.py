"""EHD1-dependent maturation of small distal appendage vesicles.

Q9H4M9, doi:10.1038/ncb3109 supports EHD1-dependent tubulation
and SNAP29 participation before ciliary vesicle completion. Resolve
a separate membrane input equivalent to one matched set of small
vesicles per completed dock. Replace a corresponding portion of
the mature l11_cep83 vesicle pulse. Keep autophagosome SNAREs separate.

At fixed assembled appendages compare IFT loading as centriolar
MICAL-L1:EHD1 availability varies. An intermediate retains one
appendage, one membrane set and one local SNAP29 set. Return
SNAP29 to its local pool after fusion. Use existing EHD1 recruitment,
with no new synthesis or inference from hepatocyte turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_micall1 import loaded
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cep83 import assembled, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DavMaturation(Component):
    source = (
        "Assume SNAP29 engagement at a competent appendage with "
        "other fusion partners permissive. Use the CEP83 unit-input "
        "1 T encounter scale. Approximate remodeling by one effective "
        "EHD1 ATP turnover per completed fusion at unit partners. "
        "Water buffered, assembly committed over this interval."
    )
    site: Stock = reads_amount(U)
    membranes: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=capture * site * membranes * snare,
                     per_cycle=[move(1, site, intermediate), spend(1, membranes), spend(1, snare)])
    fuse = cycle(rate=turnover * enzyme * intermediate * atp,
                 per_cycle=[move(1, intermediate, completed), form(1, snare),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)


membranes = cell.stock(cytosol, "distal_appendage_vesicle_sets", U)
snare = cell.stock(cytosol, "centriolar_snap29_sets", U)
intermediate = cell.stock(cytosol, "cep83_dav_snap29", U)
parts: tuple[Component, ...] = (
    DavMaturation(site=assembled, membranes=membranes, snare=snare, intermediate=intermediate,
                  enzyme=loaded, completed=docked, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {membranes: 0 * U, snare: 0 * U, intermediate: 0 * U}
