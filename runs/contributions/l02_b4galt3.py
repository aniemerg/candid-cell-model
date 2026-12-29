"""O60512, RHEA:31499. B4GALT3 adds galactose to Lc3Cer.
The 13.1 mM free GlcNAc and 63 µM GlcNAc-beta-S-pNP values
(PMIDs 9405390 and 11588157) do not measure lipid acceptor affinity.

doi:10.1111/febs.12559 supports the alternative LacCer fates.
ST3GAL5 supplies GM3 to B4GALNT1. B3GNT5 instead supplies Lc3Cer.
B4GALT3 then draws on UDP-Gal shared with B4GALT1. Track one
backbone across both routes. Other LacCer branches remain outside.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import cmp, golgi_stock, udp
from runs.contributions.l06_st6galnac2 import donor as sialic
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_b4galnt1 import precursor as gm3
from runs.contributions.l11_slc35a5 import lumen as glcnac
from runs.contributions.l12_lactose import gal
from runs.protein_turnover import degradation, synthesis


class LipidTransfer(CoreM3Step):
    source = (
        "Borrow one-sugar dilute transfer law at 1/(U² T) per active "
        "enzyme for accessible Golgi lipids. One leaving nucleotide "
        "per incorporated sugar. Protons and metals buffered."
    )


class LacCerAccess(Component):
    source = "Allow two simultaneous unit enzyme and donor demands per T."
    lipid: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(lipid, capacity=limit * lipid, grant=proportional)


laccer = golgi_stock("lactosylceramide")
lc3 = golgi_stock("lc3cer")
nlc4 = golgi_stock("nlc4cer")
parts: tuple[Component, ...] = (LacCerAccess(lipid=laccer),)
start: dict[Stock, Quantity] = {laccer: 0 * U, lc3: 0 * U, nlc4: 0 * U}
for name, site, sugar, product, released in (
    ("st3gal5", laccer, sialic, gm3, cmp),
    ("b3gnt5", laccer, glcnac, lc3, udp),
    ("b4galt3", lc3, gal, nlc4, udp),
):
    enzyme = golgi_stock("active_" + name)
    start[enzyme] = 1 * U
    parts += (
        LipidTransfer(active=enzyme, site=site, donor=sugar, product=product,
                      released=released).named(name + "_lipid"),
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced Golgi insertion at 1 U."),
        degradation(enzyme, 0.05 / T, source="Borrow B4GALNT1 mean residence of 20 T."),
    )
