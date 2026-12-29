"""Conditional gonadotrope pulse. Keep FSH outside this sulfation route.

Essentials of Glycobiology NBK579929 describes LH terminal sulfated
GalNAc. Track one accessible GlcNAc end per Golgi LH, lumping prior
processing. Use pooled compatible beta4-GalNAc transfer capacity.
Q9H2A9, PMID 11001942, human CHST8 expressed in COS-7 cells.
The 10 µM apparent Km was measured with carbonic anhydrase VI.
Use saturation only, without transferring the concentration to LH.
Add both modified states to the existing CGA and LH-beta balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l02_gal3st1 import pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l09_cga import lh_states
from runs.protein_turnover import degradation, synthesis


class LutropinSulfation(Component):
    source = (
        "Assume one GalNAc per LH and one PAPS per C4 sulfate. "
        "Borrow GALNT1 dilute transfer scale. Choose half occupancy "
        "at 1 U decorated LH and match the transfer scale at unit "
        "inputs. Proton and metal availability implicit."
    )
    transferase: Stock = reads_amount(U)
    sulfotransferase: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    paps: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    sulfation = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    extend = cycle(rate=addition * transferase * hormone * sugar,
                   per_cycle=[move(1, hormone, intermediate), move(1, sugar, udp)],
                   publish_extent=True)
    cap = cycle(rate=sulfation * sulfotransferase * paps * intermediate / (half + intermediate),
                per_cycle=[move(1, intermediate, modified), move(1, paps, pap)],
                publish_extent=True)


transferase = golgi_stock("lh_beta4galnac_transfer_capacity")
active = golgi_stock("active_chst8")
intermediate = golgi_stock("lh_lacdinac")
marked = golgi_stock("lh_galnac4s")
parts: tuple[Component, ...] = (
    LutropinSulfation(transferase=transferase, sulfotransferase=active,
                      hormone=lh_states[-1], intermediate=intermediate, modified=marked,
                      sugar=donor, udp=udp, paps=paps, pap=pap),
    *(part for enzyme in (transferase, active) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume steady supply at 1 U."),
        degradation(enzyme, 0.05 / T, source="Borrow CHST7 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    transferase: 1 * U, active: 1 * U, intermediate: 0 * U, marked: 0 * U,
}
