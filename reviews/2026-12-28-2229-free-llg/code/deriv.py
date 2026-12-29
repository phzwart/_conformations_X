
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import bf
from bf import *
import lr
def one(n): lr.jacw((n,[0])); bf.bjac((n,[0])); return n
if __name__=="__main__":
    from multiprocessing import get_context
    bfields(0)
    with get_context("spawn").Pool(2) as p: [None for _ in p.imap(one,range(N))]
