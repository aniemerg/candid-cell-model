"""PMID 24486153 links katanin to CAMSAP patch length. Apply the
shortening model to the terminal contact of CAMSAP3-positive,
unanchored epithelial ends. Assume loss of this last contact
re-exposes the same minus end. No internal gap or new end pair.
Hepatocyte abundance and lifetimes do not set local ring activity.

At fixed end input compare apical tethering and IFT74 substrate
across KATNA1 pulses. Each event releases the CAMSAP3, dimer and
position already held in protected. No second polymer debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l01_camsap3 import protected, free, end
from runs.contributions.l01_katanin import active, soluble, atp_c, adp_c, phosphate_c


class PatchShortening(Component):
    source = (
        "Rapid ring encounter with a single terminal patch. Transfer "
        "the l01_katanin 1 T unit extraction, effective one ATP "
        "charge and implicit rapid nucleotide renewal. Ignore partial "
        "shortening and protect junctionally attached ends."
    )
    ring: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    extraction = parameter(1 / (U * U * T), nonnegative=True)
    trim = cycle(rate=extraction * ring * patch * atp, publish_extent=True,
                 per_cycle=[move(1, patch, vacant), form(1, released), form(1, dimer),
                            move(1, atp, adp), form(1, pi)])


parts: tuple[Component, ...] = (
    PatchShortening(ring=active, patch=protected, vacant=end, released=free, dimer=soluble,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
