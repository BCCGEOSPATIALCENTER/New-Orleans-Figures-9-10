"""Regenerate manuscript figures from the supplied mapped rasters, without modifying originals."""
from pathlib import Path
import argparse
from derivatives import figure_analysis, lei_analysis

def main():
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=root/'REGENERATED')
    p.add_argument('--recalculate', action='store_true',
                   help='Recompute transitions and LEI from binary masks before plotting (requires more RAM).')
    args = p.parse_args()
    out = args.output.resolve()
    if out.exists() and any(out.iterdir()):
        p.error('Choose a new or empty output directory to protect existing results.')
    out.mkdir(parents=True, exist_ok=True)
    src = root/'GEOSPATIAL_OUTPUTS'
    if args.recalculate:
        calc = out/'DERIVATIVES'
        calc.mkdir()
        lei_analysis(src/'Binary_2015_Full.tif', src/'Binary_2026_Full.tif', calc)
        src = calc
    figure_analysis(src/'Built_up_change.tif', src/'LEI_10m.tif', out)
    # Export PNGs at the same nominal DPI, losslessly.
    from PIL import Image
    for name in ('Figure_New_Orleans_BuiltUp_Change', 'Figure_New_Orleans_LEI_Examples'):
        with Image.open(out/f'{name}.tif') as im:
            im.convert('RGB').save(out/f'{name}.png', dpi=(600,600))
    print('Output:', out)

if __name__ == '__main__':
    main()
