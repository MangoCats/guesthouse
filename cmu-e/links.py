"""The makers' and shops' pages of what the set names: a click on a fixture, its number, its row in a schedule or its model name opens the page."""
import re

URL = dict(
    REF='https://www.lg.com/us/refrigerators/lg-lrdcs2603s-bottom-freezer-refrigerator',
    RANGE='https://www.ikea.com/us/en/p/oerminge-range-with-induction-cooktop-stainless-steel-00591093/',
    ICE='https://www.hoshizakiamerica.com/product/km-116bak/',
    KSINK='https://www.webstaurantstore.com/advance-tabco-fs1181824r-45-fabricated-one-compartment-sink-with-24-right-drainboard-18-x-18-x-14-bowl/109FS1R241818.html',
    KSINK_SHOP2='https://www.ckitchen.com/p/advance-tabco-fs-1-1818-24r-fabricated-sink.html',
    KSINK_LOW='https://www.webstaurantstore.com/regency-44-1-2-16-gauge-stainless-steel-one-compartment-commercial-sink-with-stainless-steel-legs-cross-bracing-and-1-drainboard-18-x-18-x-14-bowl/60S1181824RX.html',
    KFAUCET='https://www.katom.com/009-K1X.html',
    TBL24='https://www.webstaurantstore.com/regency-spec-line-24-x-24-14-gauge-stainless-steel-commercial-work-table-with-4-backsplash-and-undershelf/600TSSB2424S.html',
    TBL60='https://www.webstaurantstore.com/regency-spec-line-24-x-60-14-gauge-stainless-steel-commercial-work-table-with-4-backsplash-and-undershelf/600TSSB2460S.html',
    SHELVES='https://theshelvingstore.com/products/18d-x-48w-chrome-wire-shelving-w-5-shelves',
    DRYER='https://www.bestbuy.com/product/lg-signature-9-0-cu-ft-stackable-smart-electric-dryer-with-turbosteam-and-ai-sensor-dry-brushed-black-steel/JJ8VPZWHTL',
    WASHER='https://www.bestbuy.com/product/lg-signature-5-8-cu-ft-high-efficiency-stackable-smart-front-load-washer-with-steam-and-ezdispense-brushed-black-steel/JJ8VPZWS2L/sku/6643766',
    HB_SINK='https://www.fergusonhome.com/product/summary/1871600',
    TOILET='https://www.homedepot.com/p/Glacier-Bay-12-in-Rough-In-2-Piece-1-28-GPF-Single-Flush-Elongated-Toilet-in-White-Seat-Included-N2428E-17/336961030',
    MB_SINK='https://www.lowes.com/pd/Miuara-22-in-x-15-in-Vitreous-China-White-Pedestal-Sink-Combo-for-Bathroom-or-Laundry-or-Aisle-or-Restroom-or-Outdoor-1-Faucet-Hole-and-1-Overflow-Hole/106261074',
    FAUCET='https://www.lowes.com/pd/Homewerks-Worldwide-Matte-Black-Single-Hole-1-handle-WaterSense-Waterfall-Bathroom-Sink-Faucet-with-Drain-and-Deck-Plate/5014904359',
    SHOWER_HEAD='https://www.lowes.com/pd/SR-SUN-RISE-16-Inch-Extra-Large-Rain-Shower-Head-Brushed-Nickel-304-Stainless-Steel-High-Pressure-Rainfall-Showerhead-Ultra-Thin-Water-Saving/5024421392',
    WASHER_BOX='https://supplyonline.com/fir-wmob-1-4-turn-f1807-pex.html',
    HEAD_6='https://metuspublicassets.s3.us-east-2.amazonaws.com/submittals/ME_SUBMITTAL_MSZ-FX06NL_MUZ-FX06NLHZ_iRlWX.pdf',
    HEAD_12='https://theacoutlet.com/cdn/shop/files/Specsheet-Mits-MUZ-JX.pdf',
    ERV='https://iaq.na.panasonic.com/intelli-balance-elite',
    LIGHT_BAR='https://homedepot.com/p/Lithonia-Lighting-22-38-in-Black-Integrated-LED-Vanity-Light-Bar-with-Selectable-Color-Temperature-FMVCCLS-24IN-MVOLT-30K35K40K-90CRI-MB-M6/309791401',
    LIGHT_ROUND='https://lightbulbsurplus.com/content/81384-SU-Spec%20Sheet.pdf',
    ARMCHAIR='https://www.ikea.com/sg/en/p/havberg-swivel-easy-chair-and-footstool-grann-bomstad-golden-brown-s99485324/',
    SCREEN='https://www.amazon.com/Projector-Elite-Screens-Spectrum-128-INCH/dp/B0C6CJSRYM',
    DOOR='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL15209_R7_II_(f)%20Inst%2015209.3.pdf',
    WIN_SLIDER='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL16092_R10_II_(h)%20Inst%2016092.7.pdf',
    WIN_CASEMENT='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL48480_R0_II_PLA003-A%20SS%202026-10-21.pdf',
    WIN_AWNING='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL48481_R0_II_PLA004-A%20SS%202026-10-21.pdf',
    WIN_FIXED='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL48472_R0_II_PLA001-B%20SS%202026-10-21.pdf',
    WIN_POST='https://floridabuilding.org/upload/PR_Instl_Docs/FL42309_R0_II_PER_2722_Rev1_Pella-Impervia%202.0%20MullionSystem_ss.pdf',
    EIFS_COLOR='https://jamesalexanderpaint.com/products/limewash-wall-paint-marinia-blue-green',
    LIMEWASH='https://jamesalexanderpaint.com/products/limewash-wall-paint-montagna-rossa',
    WHITE='https://jamesalexanderpaint.com/products/white-designer-limewash-paint?variant=49860557668628',
    BATH_PAINT='https://media.benjaminmoore.com/WebServices/prod/assets/stage/datasheets/TDS_0532/20200902%20532%20TDS%20US%20OKF.pdf',
    DOOR_PAINT='https://www.sherwin-williams.com/homeowners/products/emerald-urethane-trim-enamel',
    DOOR_COLOR='https://jamesalexanderpaint.com/collections/blue-limewash-colors/products/limewash-paint-blu-notte-blue')

# numbers of A-101 and A-603 -> page; the numbers that are not here have no model yet
NO = {1: 'REF', 2: 'RANGE', 6: 'KSINK', 7: 'TBL24', 8: 'TBL60', 9: 'SHELVES', 12: 'DRYER', 13: 'WASHER', 14: 'HB_SINK', 15: 'TOILET', 16: 'MB_SINK', 18: 'SHOWER_HEAD',
      21: 'HEAD_12', 22: 'HEAD_12', 23: 'ERV'}
BY_NO = {n: URL[k] for n, k in NO.items()}
BY_ID = {'ARMCHAIR': URL['ARMCHAIR'], 'OTTOMAN': URL['ARMCHAIR'], 'ICE': URL['ICE']}     # furniture and what may come after move-in have no number

# words as printed -> page, on every sheet
WORDS = [(re.compile(p), URL[k]) for p, k in [
    (r'LG LRDCS2603S', 'REF'), (r'IKEA ÖRMINGE( 005\.910\.93)?', 'RANGE'), (r'Hoshizaki KM-116BAK', 'ICE'), (r'Advance Tabco FS-1-1818-24R', 'KSINK'), (r'CKitchen', 'KSINK_SHOP2'), (r'Regency 60S1181824RX', 'KSINK_LOW'), (r'(Advance Tabco )?\bK-1X\b', 'KFAUCET'),
    (r'(Regency )?600TSSB2424S', 'TBL24'), (r'(Regency )?600TSSB2460S', 'TBL60'), (r'The Shelving Store', 'SHELVES'), (r'LG DLEX9900B', 'DRYER'), (r'LG WM9901HBA', 'WASHER'),
    (r'Swiss Madison (Chateau )?SM-WS325', 'HB_SINK'), (r'Glacier Bay N2428E-17', 'TOILET'), (r'Miuara 22 x 15 pedestal', 'MB_SINK'), (r'Homewerks waterfall faucet', 'FAUCET'),
    (r'SR SUN RISE', 'SHOWER_HEAD'), (r'FIR-WMOB', 'WASHER_BOX'), (r'M[SU]Z-FX06NL(HZ)?', 'HEAD_6'), (r'M[SU]Z-JX12WL', 'HEAD_12'), (r'(Panasonic )?FV-11ES1', 'ERV'),
    (r'Lithonia FMVCCLS 24IN', 'LIGHT_BAR'), (r'Sunlite 81384-SU', 'LIGHT_ROUND'), (r'IKEA HAVBERG', 'ARMCHAIR'), (r'(Elite Screens Spectrum )?ELECTRIC128X2', 'SCREEN'), (r'FL15209\.3', 'DOOR'), (r'FL16092\.7', 'WIN_SLIDER'), (r'FL48480', 'WIN_CASEMENT'), (r'FL48481', 'WIN_AWNING'), (r'FL48472', 'WIN_FIXED'), (r'FL42309', 'WIN_POST'),
    (r'Marinia|MARINIA', 'EIFS_COLOR'), (r'Montagna Rossa|MONTAGNA ROSSA', 'LIMEWASH'), (r'Ghiaccio|GHIACCIO', 'WHITE'), (r'Benjamin Moore Aura Bath & Spa', 'BATH_PAINT'),
    (r'Sherwin-Williams Emerald Urethane Trim Enamel', 'DOOR_PAINT'), (r'Blu Notte|BLU NOTTE', 'DOOR_COLOR')]]


def of(fixture):
    """The page of a fixture of design.FIXTURES, or None."""
    return BY_ID.get(fixture['id']) or BY_NO.get(fixture['no'])
