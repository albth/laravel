"""Pull the actual palette out of the figures the user supplied."""
import numpy as np
from PIL import Image
from collections import Counter

IMGS = {
    'zones (4.png)': '/tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/images/4.png',
    'mixture (5.png)': '/tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/images/5.png',
    'contacts (6.png)': '/tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/images/6.png',
    'clefts (7.png)': '/tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/images/7.png',
}

def saturated(px):
    r, g, b = px[..., 0].astype(int), px[..., 1].astype(int), px[..., 2].astype(int)
    mx, mn = np.maximum.reduce([r, g, b]), np.minimum.reduce([r, g, b])
    sat = (mx - mn)
    return (sat > 55) & (mx > 60) & (mx < 252)

for name, p in IMGS.items():
    im = np.array(Image.open(p).convert('RGB'))
    m = saturated(im)
    cols = im[m]
    # quantise lightly so near-identical antialiased pixels group
    q = (cols // 8 * 8)
    cnt = Counter(map(tuple, q))
    print(f'\n{name}  ({m.sum():,} coloured px)')
    for c, n in cnt.most_common(8):
        if n < 200:
            continue
        print(f'   #{c[0]:02x}{c[1]:02x}{c[2]:02x}   {n:7,} px')
