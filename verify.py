#!/usr/bin/env python3
"""Independent verifier for the Erdos #141 CPAP census log.
Checks: pi checkpoints vs known values; windows/maximal consistency;
every listed CPAP-6+ block really consists of consecutive primes
(deterministic Miller-Rabin for <2^64 + compositeness of all intermediates);
first starts vs OEIS A006560; pure-Python recount to 10^7; negative controls."""
import sys, re
KNOWN_PI={10:4,100:25,1000:168,10000:1229,100000:9592,1000000:78498,
 10000000:664579,100000000:5761455,1000000000:50847534,10000000000:455052511,
 100000000000:4118054813}
FIRST={3:3,4:251,5:9843019,6:121174811}
def is_prime(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1; r=0
    while d%2==0: d//=2; r+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):  # deterministic <2^64
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(r-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def is_cpap(start,gap,k):
    terms=[start+gap*i for i in range(k)]
    if not all(is_prime(t) for t in terms): return False
    termset=set(terms)
    return all((m in termset) or not is_prime(m) for m in range(start,terms[-1]+1))
def recount(X):
    sieve=bytearray(b'\x01')*(X+1); sieve[0:2]=b'\x00\x00'
    for i in range(2,int(X**0.5)+1):
        if sieve[i]: sieve[i*i::i]=b'\x00'*(((X-i*i)//i)+1)
    primes=[i for i in range(X+1) if sieve[i]]
    windows={k:0 for k in range(3,11)}; maximal={k:0 for k in range(3,11)}
    h=1469598103934665603; prev=prevgap=None; run=1
    for q in primes:
        if prev is None: prev=q; continue
        gap=q-prev
        h^=gap&0xff; h=h*1099511628211%(1<<64); h^=(gap>>8)&0xff; h=h*1099511628211%(1<<64)
        if gap==prevgap: run+=1
        else:
            if run>=3: maximal[run]+=1
            run=2
        for k in range(3,run+1): windows[k]+=1
        prev,prevgap=q,gap
    if run>=3: maximal[run]+=1
    return len(primes),windows,maximal,h
def main():
    log=open(sys.argv[1]).read()
    fails=[]
    def check(cond,msg):
        print(('PASS ' if cond else 'FAIL ')+msg)
        if not cond: fails.append(msg)
    for m in re.finditer(r'CHECKPOINT (\d+) pi=(\d+)',log):
        x,pi=int(m.group(1)),int(m.group(2))
        if x in KNOWN_PI: check(pi==KNOWN_PI[x],f'pi({x})={pi} known {KNOWN_PI[x]}')
    summ=re.search(r'SUMMARY X=(\d+) pi=(\d+) best=(\d+) gaphash=([0-9a-f]+)',log)
    check(bool(summ),'summary present'); X,pi,best=int(summ.group(1)),int(summ.group(2)),int(summ.group(3))
    if X in KNOWN_PI: check(pi==KNOWN_PI[X],f'pi(X)={pi}')
    rows={}
    for m in re.finditer(r'CPAP k=(\d+) windows=(\d+) maximal=(\d+) first_start=(\d+)',log):
        rows[int(m.group(1))]=(int(m.group(2)),int(m.group(3)),int(m.group(4)))
    for k,(w,mx,fs) in rows.items():
        if k in FIRST and X>=121174961: check(fs==FIRST[k],f'first CPAP-{k} start {fs} == A006560 {FIRST[k]}')
        # windows[k] = sum_{j>=k} maximal[j]*(j-k+1)
        expect=sum(rows[j][1]*(j-k+1) for j in rows if j>=k)
        check(w==expect,f'windows[{k}]={w} consistent with maximal counts ({expect})')
    check(best==max([k for k in rows if rows[k][0]>0],default=0),f'best={best} consistent')
    blocks=[(int(a),int(b),int(c)) for a,b,c in re.findall(r'CPAP6PLUS len=(\d+) start=(\d+) gap=(\d+)',log)]
    expect6=sum(rows[k][0] for k in rows if k>=6)
    # each maximal block of length j>=6 emits (j-5) CPAP6PLUS lines
    expect_lines=sum(rows[j][1]*(j-5) for j in rows if j>=6)
    check(len(blocks)==expect_lines,f'CPAP6PLUS lines {len(blocks)} == {expect_lines}')
    for ln,start,gap in blocks:
        check(is_cpap(start,gap,ln),f'CPAP-{ln} start={start} gap={gap} consecutive primes verified')
        check(gap%30==0,f'  gap {gap} divisible by 30 (necessary for k>=5, start>5)')
    # pure-Python recount anchor
    pi7,w7,m7,h7=recount(10_000_000)
    check(pi7==664579,f'python recount pi(1e7)={pi7}')
    check(w7=={3:21837,4:1569,5:1,6:0,7:0,8:0,9:0,10:0} and h7==0x67644fa7d99493a6,'python recount to 1e7 matches census.c windows+gaphash')
    print(f'python recount 1e7 windows={w7} maximal={m7} gaphash={h7:016x}')
    # negative controls
    check(not is_cpap(3,4,3),'negative: 3,7,11 not CPAP-3 (5 intervenes)')
    check(not is_cpap(121174813,30,6),'negative: shifted CPAP-6 start rejected')
    check(is_cpap(121174811,30,6),'positive: known CPAP-6 accepted')
    check(not is_prime(561) and is_prime(121174811),'MR controls (561 composite)')
    print('ALL CHECKS PASS' if not fails else f'{len(fails)} FAILURES')
    return 1 if fails else 0
if __name__=='__main__': sys.exit(main())
