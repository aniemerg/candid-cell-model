"""UPB-Q14315-Q702N8. Filament-bound Xin holds a filamin C dimer.

PMID 16631741 (van der Ven et al. 2006, Exp Cell Res; binding assays
and muscle localization): the C-terminal region present in the Xin A
and Xin C isoforms binds filamin C immunoglobulin-like domain 20,
while Xin B does not bind it. PMID 15454575 (Pacholsky et al. 2004,
J Cell Sci): the Xin repeats are a separate actin-binding motif that
stabilizes filaments. The papers map the contact and do not measure
its effect on filament turnover or a cellular rate.

Xin A carries both regions, so read mobile XIRP1 (l12_xirp1) as Xin A
and let Xin already attached to cardiac actin by two contacts capture
one mobile filamin C dimer (l12_flnc). l12_synpo2 places myopodin on
FLNC repeats 20-21, so Xin and myopodin use the same region and each
takes a whole dimer here. A dimer held on Xin is also unavailable to
sarcoglycan reinforcement, calsarcin-2, plectin and FBXL22 exchange.
That shift in partner availability is the supported consequence.

Assumed: one dimer per doubly attached Xin, and release of filamin
before Xin can loosen, which lengthens the time two ACTC1 units stay
outside CFL2 turnover. That second effect follows from the ordering
and is not measured. Binding to singly attached or mobile Xin, and
the Mena/VASP contact of Xin A and B, are left out. Hepatocyte FLNC
near 120000 copies per cell (PMID 35579278) is not a muscle value.
Count the held state once toward XIRP1, twice toward FLNC chains and
with two ACTC1 units.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l12_flnc import dimer
from runs.contributions.l12_xirp1 import two
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XinFilaminContact(TransContact):
    source = (
        "PMID 16631741 domain 20 contact. Rates assumed: the 1/(U T) "
        "encounter at unit partners and 2 T residence that l12_synpo2 "
        "uses for myopodin on the same filamin region, so the two "
        "partners differ by supply alone."
    )


held = cell.stock(cytosol, "xirp1_actc1_pair_flnc", U)
parts: tuple[Component, ...] = (
    XinFilaminContact(receptor=two, sites=dimer, occupied=held).named("l01b_xirp1_flnc_contact"),
)
# Compare myopodin-bound and sarcoglycan-bound FLNC and CFL2-released
# actin across XIRP1 pulses at fixed FLNC. Implemented and parse-checked
# only, not yet run.
start: dict[Stock, Quantity] = {held: 0 * U}
