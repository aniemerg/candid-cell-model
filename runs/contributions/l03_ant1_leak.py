"""RE-9864415. ANT1 leaks protons when fatty acids are there.

Reactome R-HSA-9864415, "AAC1 imports a proton" in Mitochondrial
Uncoupling, cites PMID 31341297 (Bertholet 2019, patch clamp of the
inner membrane; abstract read) among others: the AAC-mediated proton
current requires free fatty acids and resembles the UCP1 leak, and
ADP/ATP exchange through AAC negatively regulates that current without
abolishing it. The paper reads this as one carrier joining coupled ATP
production to uncoupled conversion.

l03_ant1 gives ANT1 its import route and its ATP-out, ADP-in exchange,
charging one drive equivalent per swap, and l03_ucp1_atp, l02_ucp2 and
l03_ucp4 already leak protons through the uncoupling proteins. The
second transport mode of this carrier was missing.

Here inserted ANT1 returns protons across the membrane, spending the
shared drive equivalents of l10_respiration, with the leak rising with
cytosolic oleate from l01_lipe and falling as cytosolic ADP, the
exchange substrate, rises. Another component sees the drive that ATP
synthase, the MCU of l03_uniporter, the phosphate and aspartate
carriers and the LETM1 exchange all use fall during a fatty acid load,
so this carrier can both make the cytosolic ATP pool and dissipate the
gradient behind it. The carrier is read and retained in both modes, so
the exchange of l03_ant1 is unchanged.

ANT1 starts empty there, so the default cell is unchanged. The leak is
written as a separate mode and not as a branch of the exchange cycle,
which overstates how independent the two are: the measured regulation
is competitive, and here it appears only through the ADP term. Protons
and pH are buffered, as in the other leak modules. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, parameter, reads_amount, spend
from runs.contributions.l01_lipe import oleate
from runs.contributions.l03_ant1 import active
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_respiration import gradient


class CarrierProtonLeak(Component):
    source = (
        "PMID 31341297 for the fatty acid requirement, the resemblance "
        "to UCP1 and the negative regulation by ADP/ATP exchange, which "
        "it reports as incomplete; the current is not mapped to U or T. "
        "Assumed: the 0.1/(U T) maximal fractional leak and the 1 U "
        "ligand midpoints of l03_ucp4, so ANT1 and UCP4 leak alike at "
        "unit carrier, and a residual tenth that ADP cannot close, "
        "which is what the paper's incomplete inhibition asks for. "
        "Cytosolic ADP stands for the exchange substrate at the "
        "cytosolic face. The carrier is retained."
    )
    carrier: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    residual = parameter(0.1, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    inward = cycle(
        rate=activity * carrier * drive * acid / (half + acid)
             * (residual + (1 - residual) * half / (half + nucleotide)),
        per_cycle=[spend(1, drive)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    CarrierProtonLeak(carrier=active, acid=oleate, nucleotide=adp_c,
                      drive=gradient).named("l03b_ant1_proton_leak"),
)
# No new stock. The carrier, cytosolic oleate and ADP and the drive
# equivalents keep their owners' policies in l03_ant1, l01_lipe,
# l10_exchange and l03_uniporter. Illustrative: insert ANT1, raise
# oleate and compare ATP output, matrix calcium uptake and the leak
# with ADP high and low.
start: dict[Stock, Quantity] = {}
