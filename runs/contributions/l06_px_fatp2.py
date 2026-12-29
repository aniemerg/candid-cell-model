"""Human-GEM 2.2.0 MAR03493 (CC BY 4.0), RHEA:47265.
Compare ACOX2 use and PMP34 exchange across peroxisomal AMACR
inputs. Keep the PHYH-derived 2R pulse apart from the 2S acid supplied
by ALDH3A2. Only esterified R is racemized. Each C19 activation
binds one CoA and cleaves one local ATP to AMP and PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_lonp2 import atp
from runs.contributions.l05_fatp2 import MicrosomalLigation
from runs.contributions.l05_pristanal_r import acid as acid_r
from runs.contributions.l06_amacr import r, s, peroxisome
from runs.contributions.l08_acot4 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pristanate import acid as acid_s
from runs.contributions.l11_pmp34 import local_amp
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PristanateActivation(MicrosomalLigation):
    source = (
        "O14975, PMIDs 11356164 and 10198260. Use a peroxisomal "
        "FATP2a cohort distinct from the microsomal pool. Assume no "
        "stereoselectivity at activation, Mg buffered and dilute "
        "0.25/(U³ T) as in l05_fatp2. Hepatocyte lifetimes in hours "
        "do not resolve local FATP2a or calibrate T."
    )


active = cell.stock(peroxisome, "active_fatp2a", U)
ppi = cell.stock(peroxisome, "ppi", U)
parts: tuple[Component, ...] = (
    *(PristanateActivation(active=active, acid=acid, coenzyme=coa, ester=ester, atp=atp,
                           amp=local_amp, ppi=ppi).named("fatp2a_pristanate_" + label)
      for label, acid, ester in (("2r", acid_r, r), ("2s", acid_s, s))),
    Access(pool=acid_r).named("peroxisomal_pristanate_2r_access"),
    Access(pool=acid_s).named("peroxisomal_pristanate_2s_access"),
    synthesis(active, 0 * U / T, source="Optional active local FATP2a supply."),
    degradation(active, 0.05 / T, source="Borrow microsomal FATP2a 20 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, ppi)}
