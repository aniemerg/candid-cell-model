"""Q8WXG9. At matched ADGRV1 and Gi2 heterotrimer vary free PDZD7
and compare Gi2-GTP made without any ligand. The cleaved ADGRV1
seven-pass subunit couples to Gi on its own. PDZD7, already recruited
to ADGRV1 in l12_ush2, takes the receptor tail and switches that
coupling off. So only the PDZD7-free receptor stock drives exchange,
and every receptor that PDZD7 or the ankle-link assembly takes up is
one less source of active Gi2 for the cyclase. No new stock: the
receptor is read and retained, one GTP replaces one GDP per exchange.
Hair cell or photoreceptor context.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_ush2 import adgrv1


class ConstitutiveGiCoupling(Component):
    source = (
        "Hu 2014 J Biol Chem 289:24215 (transfected cultured cells, "
        "as recalled, not re-read here) the VLGR1 beta subunit "
        "lowers cAMP through G-alpha-i without ligand, and PDZD7 "
        "binding inhibits that coupling. Reported as cAMP responses, "
        "not as an exchange rate. Assumed: complete loss of coupling "
        "in every PDZD7-containing state, and one tenth of the "
        "1/(U U T) agonist-receptor exchange scale of l08_gnai2 for "
        "the unliganded receptor. Gi2 stands for the Gi family. The "
        "harmonin-bound receptor of l02_ankle_harmonin has no "
        "measured coupling and is left out, not set to zero. The "
        "Gs and Gq coupling reported elsewhere is also left out."
    )
    receptor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = parameter(0.1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=exchange * receptor * trimer * donor,
                     per_cycle=[move(1, trimer, loaded), move(1, donor, displaced)],
                     publish_extent=True)


# The receptor, Gi2 and guanine nucleotide stocks keep their owners and
# policies. Intrinsic hydrolysis back to Gi2-GDP stays in l08_gnai2.
parts: tuple[Component, ...] = (
    ConstitutiveGiCoupling(receptor=adgrv1, trimer=resting, loaded=active, donor=gtp,
                           displaced=gdp).named("l06_adgrv1_constitutive_gi_coupling"),
)
start: dict[Stock, Quantity] = {}
