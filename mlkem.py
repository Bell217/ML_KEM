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
    j = 0
    while j < 256:
            a0 = a[c]
            a1=a[c+1]
            a2=a[c+2]
            a+=3
            d1=a0+256*(a1%16)
            d2=a1//16+16*a2
            if d1 < q:
                coeffs.append(d1)
                j += 1
            if d2 < q and j < 256:
                coeffs.append(d2)
                j += 1
    return coeffs

def bytes_to_bits(by):
    c = by.copy()
    bits = []
    for j in range (len(by)):
        for o in range(8):
            bits.append(c[j] % 2)
            c[j] //= 2

    return bits

def prf(sigma,c):
        p = sigma + bytes([c])
        pr = hashlib.shake_256(p).digest(64)
        return pr

def sample_poly_cbd_eta1(pr):
        f = [0] * 256
        bits= bytes_to_bits(pr)

        x = 0
        y = 0
        for a in range(256):
            for j in range(eta1):
                x += bits[2*a * eta1 + j]
                y += bits[2*a * eta1 + eta1 + j]
            f[a] = (x - y) % q
        return f


def sample_poly_cbd_eta2(pr):
    f = [0] * 256
    bits = bytes_to_bits(pr)

    for a in range(256):
        for j in range(eta1):
            x = 0
            y = 0
            x += bits[2 * a * eta2 + j]
            y += bits[2 * a * eta2 + eta2 + j]
            f[a] = (x - y) % q
    return f

def bits_to_bytes(b):

def byte_encode(f, d):

    b = [0] * (256 * d)
    for i in range(256):
        a = f[i]
        for j in range(d):
            b[i * d + j] = a % 2
            a = (a - b[i * d + j]) // 2

    return bits_to_bytes(b)

def byte_decode(b,d):

def poly_compress (x,d):
    return round((2**d*x)/q)%2**d

def poly_decompress():

def ntt (f):
    fc=f.copy()

    start=0
    ind=0

    for length in (128,64,32,16,8,4,2):
        for start in range (0,256,2*length):
            zeta=zetas1[ind]
            ind+=1
            for j in range(start,start+length):
                t=zeta*fc[j+length]%q      #steps 8-10 done modq
                fc[j+length]=(fc[j]-t)%q   #steps 8-10 done modq
                fc[j]=(fc[j]+t)%q          #steps 8-10 done modq
    return fc

def inv_ntt():

def base_case_multiply(a0, a1, b0, b1, gamma):
    c0 = (a0 * b0 + a1 * b1 * gamma) % q  #steps 1-2 done modq

    c1 = (a0 * b1 + a1 * b0) % q          #steps 1-2 done modq
    return c0%q, c1%q

def multiply_ntt(fc, gc):
    o = 0

    h = [0] * 256
    for o in range(128):

        h[2 * o], h[2 * o + 1] = base_case_multiply(fc[2 * o], fc[2 * o + 1], gc[2 * o], gc[2 * o + 1], zetas2[o])
    return h


def k_pke_keygen (d):

    r= hashlib.sha3_512(d+bytes([k])). digest()
    rh = r[:32]
    sig = r[32:]
    no = 0

    am = [[0, 0],
          [0, 0]]
    for i in range(2):
        for j in range(2):
            am[i,j] = sample_ntt(rh, j, i)

    s=[0]*2

    for i in range(2):
        s[i] = sample_poly_cbd_eta1(prf(sig,no))
        no += 1

    e=[0]*2

    for i in range(2):
        e[i] = sample_poly_cbd_eta1(prf(sig,no))
        no += 1

    s=[0]*2
    for j in range(2):
        s[i] = ntt(s[i])  # FIPS203 (2.9)


    e=[0]*2
    for i in range(2):
        e[i]=ntt(e[i])    # FIPS203 (2.9)

    for i in range(2):
        c=0
        tntt=[0]*2
        for j in range(2):
                    c[i]=poly_add(c[i], multiply_ntt(am[i][j], s[j]))
                    tntt[i]=c[i]+e[i]

    eke=b""
    for i in range (2):
        eke += byte_encode(tntt[i], 12)
        eke += rh

    dke = b""

    for i in range(2):
        dke += byte_encode(s[i], 12)

    return eke, dke

def pke_encrypt(eke,m,r):
    n = 0

    tntt=[0]*2
    for i in range(2):
        tntt[i] = byte_decode(eke[0:384 * 2],du)

    rho = eke[384 * 2:384 * 2 + 32]

    am = [[0, 0],
          [0, 0]]
    for i in range(2):
        for j in range(2):
            am[i,j] = sample_ntt(rho, j, i)

    for i in range(2):
        for j in range(2):
            am[i][j] = sample_ntt(rho, j, i)

    y = [0] * 2
    for i in range(2):
        y[i] = sample_poly_cbd_eta1(prf(rho,n))
    n += 1

    e1 = [0] * 2
    for i in range(2):
        e1[i] = sample_poly_cbd_eta2(prf(rho,n))
        n += 1

    e2 = [0] * 2
    for j in range(2):
        e2[j] = sample_poly_cbd_eta2(prf(rho,n))
        n += 1

    yntt=[0] * 2

    for i in range(2):
        yntt[i] = ntt(y[i])

    ae = [[0, 0],
              [0, 0]]
    at = [[0, 0],
          [0, 0]]
    for i in range(2):
        for j in range(2):
            at[i][j] = ae[j][i]

    u = [[0] * 256 for i in range(2)]

    for i in range(2):
        for j in range(2):
            tmp = [[0] * 256 for i in range(2)]
            tmp[i] = poly_add(tmp[i], inv_ntt(multiply_ntt(ae[i][j],yntt[j])))

    for i in range(2):
        u[i] = poly_add(tmp[i], e1)

    eta = poly_decompress(byte_decode(m,1),1)

    v = [[0] * 256 for i in range(2)]

    for j in range(2):
        v[j] = poly_add(inv_ntt(multiply_ntt(tntt[j], yntt[j])), e2[j], eta)

    c1 = []
    c2 = []
    for i in range(2):
        c1.append(byte_encode(poly_compress(u[i], du),du))
        c2.append(byte_encode(poly_compress(v[i], dv), dv))
    c = b"".join(c1 + c2)
    return c

def poly_add (a,b):
    c=[0]*256
    for i in range(2):
        c[i]=(a[i]+b[i])%q
    return c

def poly_sub(a,b):
    c = [0] * 256
    for i in range(2):
        c[i] = (a[i] - b[i]) % q
    return c

def pke_decrypt(dk,c):
    for i in range(2):
        c1=c[0:32*du*2]
        c2=c[32*du*2:32(du*2+dv)]

    u=[0]*2
    v=[0]*2

    for i in range(2):
        c1[i]=c1[i*32*du:(i+1)*32*du]
        c2[i]=c2[i*32*dv:(i+1)*32*dv]
        u.append(poly_decompress(byte_decode(c1[i],du),du))
        v.append(poly_decompress(byte_decode(c2[i],dv),dv))

    sntt=[0]*2
    for i in range(2):
        sntt[i] = byte_decode(dk, 12)

    w=[0]*2
    m=[0]*2
    vv=[0]*2
    uv=[0]*2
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
    k=ki[:32]
    r=ki[32:]
    c=pke_encrypt(ek,m,r)
    return k,c

def decaps_internal(dk,c):

def keygen(d,z):
    d=secrets.token_bytes(32)
    z=secrets.token_bytes(32)

    if d==None or z==None:
        raise ValueError
    ek,dk=keygen_internal(d,z)
    return ek,dk

def encaps(ek):


def decaps(dk,c):















