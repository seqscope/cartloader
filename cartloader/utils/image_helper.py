import rasterio
import os 

def check_north_up(filename):
    with rasterio.open(filename) as src:
        t = src.transform
        return not (t.e > 0 or t.b != 0 or t.d != 0)
