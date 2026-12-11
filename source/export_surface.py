# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import author as a
from audit import W
p,f=a.triangles(W)
a.write(W.parent/"native-surface-decode.json",a.license(source=a.pin(W),p=p,f=f))
