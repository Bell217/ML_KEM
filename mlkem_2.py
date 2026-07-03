import secrets
import hashlib

n = 256
q = 3329
zetas1= [1,1729,2580,3289,2642,630,1897,848,
         1062,1919,193,797,2786,3260,569,1746,
         296,2447,1339,1476,3046,56,2240,1333,
         1426,2094,535,2882,2393,2879, 1974,821,
         289,331,3253,1757,1197,2304,2277,2055,
         650,1977,2513,632,2865,33,1320,1915,
         2319,1435,807,452,1438,2868,1534,2402,
         2647,2617,1481,648,2472,3110,1227,910,
         17,2761,583,2649,1637,723,2288,1100,
         1409,2662,3281,233,756,2156,3015,3050,
         1703,1651,2789,1789,1847,952,1461,2687,
         939,2308,2437,2388,733,2337,268,641,
         1584,2298,2037,3220,375,2549,2090,1645,
         1063,319,2773,757,2099,561,2446,2594,
         2804,1092,403,1026,1143,2150,2775,886,
         1722,1212,1874,1029,2110,2935,885,2154]

zetas2=[17,-17,2761,-2761,583,-583,2649,-2649,
        1637,-1637,723,-723, 2288,-2288,1100,-1100,
        1409,-1409,2662,-2662,3281,-3281,233,-233,
        756,-756,2156,-2156,3015,-3015,3050,-3050,
        1703,-1703,1651,-1651,2789,-2789,1789,-1789,
        1847,-1847,952,-952,1461,-1461,2687,-2687,
        939,-939,2308,-2308,2437,-2437,2388,-2388,
        733,-733,2337,-2337,268,-268,641,-641,
        1584,-1584,2298,-2298,2037,-2037,3220,-3220,
        375,-375,2549,-2549,2090,1645,-1645,
        1063,-1063,319,-319,2773,-2773,757,-757,
        2099,-2099,561,-561,2466,-2466,2594,-2594,
        2804,-2804,1092,-1092,403,-403,1026,-1026,
        1143,-1143,2150,-2150,2775,-2775,886,-886,
        1722,-1722,1212,-1212,1874,-1874,1029,-1029,
        2110,-2110,2935,-2935,885,-885,2154,-2154]

k = 2
eta1 = 3
eta2 = 3
du = 10
dv = 4

rand = secrets.token_bytes(32)

def g (c):
    r1 = hashlib.sha3_512(c).digest()
    rho = r1[:32]
    sigma = r1[32:]
    return rho,sigma

def sample_ntt(rho, col, row):
    coeffs = []

    z = rho + bytes([col]) + bytes([row])
    a = hashlib.shake_128(z).digest(1024)

    c = 0
    je = 0
    while je < 256:
            a0 = a[c]
            a1=a[c+1]
            a2=a[c+2]
            a+=3
            d1=a0+256*(a1%16)
            d2=a1//16+16*a2
            if d1 < q:
                coeffs.append(d1)
                je += 1
            if d2 < q and je < 256:
                coeffs.append(d2)
                je += 1
    return coeffs

def bytes_to_bits(b):
    c = b
    bits = []
    for jm in range (len(b)):
        for o in range(8):
            bits.append(c[jm] % 2)
            c[jm] //= 2

    return bits

def bits_to_bytes(b):
    l=len(b)//8
    if len(b)%8!=0:
        raise ValueError
    by=[0]*l
    for i in range(8*l):
        by[i//8]=by[i//8]+b[i]*2**(i%8)
    return by

def prf_eta1(sigma,c):
        p = sigma + bytes([c])
        pr = hashlib.shake_256(p).digest(64*eta1)
        return pr

def prf_eta2(sigma,c):
    p = sigma + bytes([c])
    pr = hashlib.shake_256(p).digest(64 * eta2)
    return pr

def sample_poly_cbd_eta1(pr):
        f = [0] * 256
        bits= bytes_to_bits(pr)

        x = 0
        y = 0
        for a in range(256):
            for js in range(eta1):
                x += bits[2*a * eta1 + js]
                y += bits[2*a * eta1 + eta1 + js]
            f[a] = (x - y) % q
        return f


def sample_poly_cbd_eta2(pr):
    f = [0] * 256
    bits = bytes_to_bits(pr)

    for a in range(256):
        for jt in range(eta1):
            x = 0
            y = 0
            x += bits[2 * a * eta2 + jt]
            y += bits[2 * a * eta2 + eta2 + jt]
            f[a] = (x - y) % q
    return f


def byte_encode(f, d):

    b = [0] * (256 * d)
    for i in range(256):
        a = f[i]
        for jx in range(d):
            b[i * d + jx] = a % 2
            a = (a - b[i * d + jx]) // 2

    return bits_to_bytes(b)

def byte_decode(b,d):
    bi=bytes_to_bits(b)
    f=[0]*256
    for i in range(256):
        for jo in range(d-1):
            f[i]=bi[i*d+jo]*(2**jo)%q
    return f

def poly_compress (x,d):
    return round((2**d*x)/q)%2**d

def poly_decompress(y,d):
    return round((q//2**d)*y)

def ntt (f):
    fc=f.copy()

    ind=0

    for length in (128,64,32,16,8,4,2):
        for start in range (0,256,2*length):
            zeta=zetas1[ind]
            ind+=1
            for jh in range(start,start+length):
                t=zeta*fc[jh+length]%q      #steps 8-10 done mod q
                fc[jh+length]=(fc[jh]-t)%q   #steps 8-10 done mod q
                fc[jh]=(fc[jh]+t)%q          #steps 8-10 done mod q
    return fc

def inv_ntt(ft):
    fn = ft.copy()

    ind = 127

    for length in (2,4,8,16,32,64,128):
        for start in range(0, 256, 2 * length):
            zeta = zetas1[ind]
            ind -= 1
            for jl in range(start, start + length):
                t = fn[j]
                fn[j]=t+fn[jl+length] % q  # steps 9-10 done mod q
                fn[jl+length] = zeta*(fn[jl+length] - t) % q  # steps 9-10 done mod q
    for i in range(256):
        fn[i]=fn*3303%q       #multiply every entry by 3303 mod q
    return fn


def base_case_multiply(a0, a1, b0, b1, gamma):
    c0 = (a0 * b0 + a1 * b1 * gamma) % q  #steps 1-2 done mod q

    c1 = (a0 * b1 + a1 * b0) % q          #steps 1-2 done mod q
    return c0%q, c1%q

def multiply_ntt(fc, gc):

    h = [0] * 256
    for o in range(128):

        h[2 * o], h[2 * o + 1] = base_case_multiply(fc[2 * o], fc[2 * o + 1], gc[2 * o], gc[2 * o + 1], zetas2[o])
    return h

def poly_zero(s):
    return [0]*s

def k_pke_keygen (d):

    r= hashlib.sha3_512(d+bytes([k])). digest()
    rh = r[:32]
    sig = r[32:]
    no = 0

    poly=list[int]

    am:list[list[poly]]= [[poly_zero(256), poly_zero(256)],
          [poly_zero(256),poly_zero(256)]]
    for i in range(2):
        for jo in range(2):

            am[i][jo] = sample_ntt(rh,jo,i)

    s: list[poly]=[poly_zero(256), poly_zero(256)]

    for i in range(2):
        s[i] = sample_poly_cbd_eta1(list(prf_eta1(sig,no)))
        no += 1

    e:list[poly]=[poly_zero(256), poly_zero(256)]

    for i in range(2):
        e[i] = sample_poly_cbd_eta1(list(prf_eta1(sig,no)))
        no += 1

    s:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
        s[i] = ntt(s[i])  # FIPS203 (2.9, page 10)


    e:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
        e[i]=ntt(e[i])    # FIPS203 (2.9, page 10)


    tntt:list[poly] = [poly_zero(256), poly_zero(256)]
    for i in range(2):
        for jn in range(2):
            c:list[poly] = [poly_zero(256), poly_zero(256)]
            c[i]=poly_add(c[i], multiply_ntt(am[i][jn], s[jn]))
            tntt[i]=c[i]+e[i]

    eke=b""
    tntt:list[poly] = [poly_zero(256), poly_zero(256)]
    rho=r[:32]
    for i in range (2):
        eke += byte_encode(tntt[i], 12)
        eke += rho

    dke = b""
    for i in range(2):
        dke += byte_encode(s[i], 12)

    return eke, dke

def pke_encrypt(eke,m,r):
    nm = 0

    poly=list[int]
    tntt:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
        tntt[i] = byte_decode(eke[i*384:(i+1)*384],du)

    rho = eke[384 * 2:384 * 2 + 32]

    am:list[list[poly]] = [[poly_zero(256), poly_zero(256)],
          [poly_zero(256),poly_zero(256)]]
    for i in range(2):
        for jw in range(2):
            am[i][jw] = sample_ntt(rho, jw, i)

    for i in range(2):
        for jg in range(2):
            am[i][jg] = sample_ntt(rho, jg, i)

    y:list[poly] = [poly_zero(256), poly_zero(256)]
    for i in range(2):
        y[i] = sample_poly_cbd_eta1(list(prf_eta2(r,nm)))
    nm += 1

    e1:list[poly] = [poly_zero(256), poly_zero(256)]
    for i in range(2):
        e1[i] = sample_poly_cbd_eta2(list(prf_eta2(r,nm)))
        nm += 1

    e2:list[poly] = [poly_zero(256), poly_zero(256)]
    for ju in range(2):
        e2[ju] = sample_poly_cbd_eta2(list(prf_eta2(r,nm)))
        nm += 1

    yntt:list[poly]=[poly_zero(256), poly_zero(256)]

    for i in range(2):
        yntt[i] = ntt(y[i])

    ae:list[list[poly]] = [[poly_zero(256), poly_zero(256)],
          [poly_zero(256),poly_zero(256)]]
    at:list[list[poly]] = [[poly_zero(256), poly_zero(256)],
          [poly_zero(256),poly_zero(256)]]
    for i in range(2):
        for ji in range(2):
            at[i][ji] = ae[ji][i]

    u:list[poly] = [poly_zero(256), poly_zero(256)]

    for i in range(2):
        for jd in range(2):
            tmp:list[poly] = [poly_zero(256), poly_zero(256)]
            tmp[i] = poly_add(tmp[i], inv_ntt(multiply_ntt(ae[i][jd],yntt[jd])))

    for i in range(2):
        tmp:list[poly] = [poly_zero(256), poly_zero(256)]
        u[i] = poly_add(tmp[i], e1)


    eta = poly_decompress(byte_decode(m,1),1)
    v:list[poly] = [poly_zero(256), poly_zero(256)]
    tem:list[poly]=[poly_zero(256), poly_zero(256)]

    for ja in range(2):
        tem[ja] = poly_add(inv_ntt(multiply_ntt(tntt[ja], yntt[ja])), e2[ja])
        tem[ja]+=eta

    c1 = []
    c2 = []
    for i in range(2):
        c1.append(byte_encode(poly_compress(u[i], du),du))
        c2.append(byte_encode(poly_compress(v[i], dv), dv))
    c = b"".join(c1 + c2)
    return c

def poly_add (a,b):
    poly = list[int]
    c: list[poly] = [poly_zero(256), poly_zero(256)]
    for i in range(2):
        c[i] = (a[i] - b[i]) % q
    return c

def poly_sub(a,b):
    poly=list[int]
    c:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
        c[i] = (a[i]-b[i]) % q
    return c

def pke_decrypt(dk,c):

    poly=list[int]
    u:list[poly]=[poly_zero(256), poly_zero(256)]
    v:list[poly]=[poly_zero(256), poly_zero(256)]

    for i in range(2):
        c1=c[i*32*du:(i+1)*32*du]
        c2=c[i*32*dv:(i+1)*32*dv]
        u.append(poly_decompress(byte_decode(c1[i],du),du))
        v.append(poly_decompress(byte_decode(c2[i],dv),dv))

    sntt:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
        sntt[i] = byte_decode(dk, 12)

    w:list[poly]=[poly_zero(256), poly_zero(256)]
    m:list[poly]=[poly_zero(256), poly_zero(256)]
    vv:list[poly]=[poly_zero(256), poly_zero(256)]
    uv:list[poly]=[poly_zero(256), poly_zero(256)]
    for i in range(2):
            w[i] = poly_sub(vv[i], inv_ntt(multiply_ntt(sntt[i],ntt(uv[i]))))
            m[i] = byte_encode(poly_compress(w[i], 1), 1)
    return m

def keygen_internal(d,z):
    ek,dk=k_pke_keygen(d)
    h=hashlib.sha3_256(ek).digest()
    dkn=dk+ek+h+z
    return dkn

def encap_internal(ek,m):
    h= hashlib.sha3_512(ek).digest()
    ki=m+h
    kp=ki[:32]
    r=ki[32:]
    c=pke_encrypt(ek,m,r)
    return kp,c

def decaps_internal(dki,c):
    dk=dki[0:384*k]
    ek=dki[384*k:768*k+32]
    h=dki[768*k+32:768*k+64]
    z=dki[768*k+64:768*k+96]
    mv=pke_decrypt(dk,c)
    kv,rv=g(mv+h)
    kr=j(z+c)
    cv=pke_encrypt(ek,mv,rv)
    if c!=cv:
        kv=kr
    return kv

def j(s):
    jh=hashlib.shake_256(s).digest(32)
    return jh

def keygen():
    d=secrets.token_bytes(32)  #FIPS 203 rule: approved RGB,min 128 bits security strength
    z=secrets.token_bytes(32)  #FIPS 203 rule: approved RGB,min 128 bits security strength

    if d is None or z is None:
        raise ValueError
    ek,dk=keygen_internal(d,z)
    return ek,dk

def encap(ek):
    m=secrets.token_bytes(32) #FIPS 203 rule: approved RGB,min 128 bits security strength
    if m is None:
        raise ValueError
    ko,c=encap_internal(ek,m)
    return ko,c

def decaps(dk,c):
    kv=decaps_internal(dk,c)
    return kv

