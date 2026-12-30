"""Normalized GPL letters of the two u paths, before energy fibration."""
from v20sing_bu import roots,paths,q
hats=[{k:((v-q)/(p-q)).reduce()for k,v in roots.items()}for p in paths]
