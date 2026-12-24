def verify_upper(p=51, q=100):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    A little-endian bit mask marks the nonzero terms among 2749 integers.
    For these terms the eight byte planes of 2*abs(x)-(x<0) follow, low first.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[5,5,u,u], R,S[3,3,u,u], bias[2,5,5,3,5,2]. All arrays are row-major.
    R,S replace C,F at unit surplus for positive nonfull row sizes.
    """
    from base64 import b85decode
    from fractions import Fraction
    from itertools import product
    from lzma import decompress

    def check(ok, label):
        if not ok:
            raise ValueError(label)

    check(type(p) is type(q) is int and min(p,q)>0, 'rate')
    table = (
        b'000010RR90|NsC0{{Roc@;^AY{%`W0%$6@1G7@%Mc7G7{@U87A$+IB}WICcNxuis&{m4Z3_BudxDYb*2Bu;H8`lT2#&BfYUMjV}>FJ8sx@VE}+BdfJ!<kND#cq#46^wx^>IYA>+wf7z{*F!evd~h63GGN06KGLlfZ3CmaJ{)`%=coXswAg4${8o!!z_u@t_Y'
        b'VvHZR4j0?%o@m8vRh%t;~$NWkX2l!Kl)^;>m+s3J_+=0f=lTfuG|Ys$7a;js7E6&d~d?e<+fg|L`a&WxW=!Lo_m44&p<qZH!Ve0+q5##oY_+fy1ylqPH0Bxtt{5gE1nPK0&IfHaEX$tPBKOVvm)xt$Td};g@Iy%pmJtx6(HO;~W5g$1oO$CvZoSfIB74li@2'
        b'SH_j!*fYJNh2%t5xXCgX*f-PH-52UqJT4kdHFql}cC*}$l%pjQK3q4(}HW|pT;XN_$X$AopMu`6_+6xu<34J-3<$u!CHk#_p3waH;(F#0?mRM=13SGXNGb@iqCWjQKTlRBF_O)8M$prD%S1H~n1#%+Hy@sd@Rv=HPT3a<roJ=|BJb@3Stp1(-yydUAv(1Q|R'
        b'9RgkC%6|y1sc^|X^iYfuGy{sb^F&7LNIQtNgB7sm3TTJ6Ql6Vu!ORvf&--)+l(FMhIvwSO<p&|gmSA7!lV|gy~RvSXx9^CuvUB50^_clbWvX7{CNuj<}ElUS)irjNOL#CVX*`ED>42vaFu=1s%YV&Z%XOc95sjB0l*14JMK&z#{K|RA;HO#cs1NN?VdVy241'
        b'~TFMKny^puOC5NNf-Q<d9KRSGkDVCpG-bo*N4*KH`dzQ2)w$0_a1!d4FC7^_{)*K<IV8-?9trEM_}+|OJNOb}5L`-w2rQ3HPs19gX`f--@CxI`g0D{NK$03(%qEPFZUzj7_huo;wVm7bl~`b7bkV~gx~hPA}$C3{d9r;2H#<2@Dn;P@bBEe~O5|2~t=W}lD('
        b'Oul2xMXn64RdKqeCj&vy0@RVHv;WA#Ggsv-lCcUCa|P8+f1(dC$G+dtB-7X9IotJPfYMGG=)p%TC**lE#>OX6II^o0=YIQE3M6O;Ke@Yw6YhHbPjb1J%YhK5K&YX=Z#6O(;cdU@!m;JW>ze_GvCj4vp5w^Nn$wDOj`pprc=Jb2yIZ<j@Tv;DR0e8z#&kPmt*'
        b'az(Ez1nftc@6B>SFmEt%K}_)c3s>9l~g@L=0x2H`pU*@Zb>jV~YpO;>G5GzQN#ckulWAaBjI$Mc-;KGCCH-?);KsaS@Srap*K3dp~oSk)7uxNqO<Rxay3vqitLt)@kK+aEQr!^2HN;B#9=D2MG+Rl@Gwv@)2$w3aT(0?)r4JJBkRa!9!x`VVAI^;$uxCCdJq'
        b'EE4MFn+pfb*`W{DIG}@QEE;1=!Q`|F_jtE~#UfLqz{)Yv3`Y)1%OCA>Y*}sa52MEGtjt!){26e{LAk$Yf*bcpfU&n!0^#!X0vc)}ErlnCzuJw7YXuRs+#hz5lL-|hP95pybETIv?psaTl2{?v%0DC{4j+tnWfg=hkVmAe|S|5g;@#II$f8n8v&TP+cRrxws2'
        b'>0TVho(s%euId|jVN;oi6+R@1x5L>;&vhN+>xX5&7aI+!^;w9_EnU=2V{BygkPx_BB>e?+^Sr9Svhi70#|bd+`Dz@LIWhv*r%Hy-X3r~>u@oQt@2Yx|KYYT(dT#c36YiZPAO}+e_9ow$kd~l0m)kKKe6k?+2etHLNHMK@C`?)KYj<0%(XmES>-wI1ou(pN0G'
        b'7;d!5#*SrT!MvW&J(jKX0rL5dU_1`8;tkX2dF-LvFN{bE+|&(-mz_MH&1_2H&I+o#Haa-5+r-~)pBg-(mV?UW-T{JsbXVaZ0$Gk3Qb0@^d0QX%5>c#1oFkEghk{+JyhQ>&8OV13aLDQ-Uq8O}5=m8Xgr<PHYqoXtd3*2ALI%D36+bg-<*$}NFDtLl7r4W;1p'
        b'CHzn*Lob0F?aaclrJH%Y+&+U0{!>!Y@MQSs7wp(U?U-Puo%D1N`V5_^&rI*{mGtP?)T%5yhOd<q2(NL_YZ^$xq_^cRl@ho7&9sndmpBoO119DB)7@oh`b_ZTo*8Io6&-GX3he5A#XaNDqtgHlOX%zdBEMTQ3eDQxvcjOq2hbB<BX0s%x5~Bx5#;mAJ(}pv{x'
        b'Bwn_ouq+Egjo+K9$;@3nyYUiHl2fe=ZLVMaSM97kM_%2o3o9E<NC3ZvpoCsLpk_;~LRtQ)48WvuaRqR)WL`er$L5i+(~RNMDR_-l>iJrLwp{UJJK&3?*rc7XPj_Ix76vqDUv>-a=z0e6$!2A#*@!t8^b#ku#W|+>8a?x$;&SAjpnXFIL%?yOSr4p%vyoDh`~'
        b'O($)4Fx`?p!>=GP_irVOta}*%>@o{zPJ3X4<&SJf<qhG$`uzXVUNe*+fq+i_B93<5KMU%l~;LV=Q*eWysVvmigrcGxyh`Nm;ec%%W&U-^bHw-1N<14!R7B*Wl1#VK(ge*!2WS4p+l*0iv&}Us63<`gzqU+@#N&t>wPh`zWhLDXxlg`^V7f_%&-SrNC5xLGP9'
        b'>tGK4=LujhC=t&gaY>BX3uR{lrag6K=i~Q74|s^C=q7q;zqVxieCX0E{0!w@umq>tgvh~vB~fklm-bEU_5;>au9j)SiLXj#iK~Yr~IPt=mb=MDwm9|USynt<A1k*>EQne`sN)RF9-v(%QHK4E)15IhVPrpKg=8CG+o?dvFz@4d6nLx+TTPhZP4|Gv7vbLf`L'
        b'4%8PrV(B&f6M-`lsRw@-^`2Tmpt_Xtj3%g>j75KK~S;Dk9caQ{*_`T`Z;k=AoeH_ouSb34h5T@An<aidZ-Az&aI(B;5Ue?oC24T0*va}<xKK!ZfEFX7V<W=v%azN5?6PQMe9j=n6<PDn$S-ItByN?XebXmB?&Xa>sKL*g<I(#rPOptWjCzP{swiRLXID&(lD'
        b'-l0zwMGikABkdyy@{*_Pl4$zxmtVRe&WfKc|1q~-z2F!A=$T-euKuP?ny-S4hw5RRK??hXVMjp9vE7kUxg-ZTp&kitygy$)ba^-(2A}6*33~sYLayB)++|w1^RwSse(qkFjfG_|bk)Mu3$oW~`5me5^9F;{?!imtR>9QWbyxk1AmgoJ3bz-O(UcU;z<c;f$7'
        b'Z<FkxB?)h2$hGvv``O<7NLKeCSml!kq{LiPqd)AI2V38RHL%NFgpr$xxE}0sU9`rBzYgoEAM-2<NA~>stg5IS@<$iej`^8q4c5;xkO)Ii{`Xl$^5axI|SA>BiH=xMJi6OhX3M_$W8Nb&xy)cO#{W^_OFtT9SN8_gIy55+u&Jz9GVkdzgg^5ZGoS7IaH+PhR;'
        b'`@q;-7fSL11;UH$#UR_|5hCk^4@6pj)nWpQ>yc&#+tWa)TiTA<g+T;voEe)~CdNPIgVkjQ=><;mz1_)mhZ|lKIyOonRF(_U0bceT}5;42sFpL1e&o$L_Oo6020)lFu2P7}@w6^2OI~tAyP9)p>Rn-^7v`OQA$I=dDnRSy4<(%@&@jj)D>`4n2^M*ypHdkT3_'
        b'QJ7w=>#wGlRlUaH{X&y?E2!nzUNM>{AFv*CUheR1up`X=jo#kbe=AHj&mN7+-j~kvm_s({#Xdx0K>vuu~cFV4v2CTVWx6N(~C1MlhH--9_$Ua!vL`rhn_jTxlU-3TH`T`s&mcn)<~ux9{@%%Fyr9XEq9d8x?R>hxbaf3F|)kN<+LrjF0h2a5a1&TgIf>W)3p'
        b'S3;TN}^`1!5)Gt2$hHm{ahJp#psvsq?5ye3;Y!Pd-7BIO1tHx#Q8m@_$_)&<#w#mYb_P$x9fCcXLpu&L@WII%MhxJzC@l1672+EjjOOLsgGVMu!~`jaWCoj|EO1!QD!$?bfyY&VNz$jI~GbbJwafy?=RyfQ&kXLDAkb-}V&&3v$F0|nfW9=>>>9mS|2m^jFJ'
        b'y$V=D0nz`X<SH<4$dyi_U2n@bSoPv#jBW~5GQSL7yll0;H;2dLL{K&^BU8$}%T#~g==gA|RNpnOqu3Q%pOqZ{)r`3=*x^n-92;Q>JvRA1i0e*Ae3B01*Z*b8AL;8I2T>5$)}S3aZxg_uyu7Cj{y2F@Vr}5RdMmJGwOcQyB#$@F9|)ho{o%nbQaC&H@*-tNIV'
        b'x1xJ5Ytg)GKJvSW|>1wo(p-C~);?zN=TX6!Wx|N=f|NnsKs^4y<s|vrL7!`*vz`X<Mg}PE8Bn&=Rm^C+#Z{iaAEZVZYufd>Y-y=v3jN;n_lww*S{ZZ$dtY!M=3DYD$w|hroJDyFw{K=~tF)T+k;9z^0U<btt~*PaD2tY77K^D79bnMFW&ar|%AHg&7I|ly!+'
        b'8O8HIGfF3pHSAZs=xV6KT-z?>tdl)Zx?D<o%+#WieLj^uKvzbUfBd{$xk|A9~g&yL#<tzU7bX)oZ^6`uGFHTZ%No+m|932F||A*tBfL0~gTAlO*j{mv^j$UJXY9eR#^A<EfTWx^mMq~mew1medh7CQJ&cGk}$za+Olj1f9zc(ATujb@a8xMa>nk&c~ca(8F>'
        b'qt|eP*ppMD+u8N4KX37bzK;!E1CH0m}#hDx)}O`b>x*=o1#ttVc)3;`~U9CkLEA^#rozo_^km*Jn0nQgMTv`+;}+DrZxHJB2q`7fMz!i8oW%vrZ8=lmwS?H6;H3!)}V=6)C@RB|54;a^Ps$b9reecO_3vJE*3T9^_x=Sb{)yAHgTB*lkWqjvZSBm8xF5=&=C'
        b'x#DZC}tZ-P_jY!Wp!=hTyUsJQzB6CuFxcGjn5O^mpc-q8+?=U>j##yuRD#gIg>P3=V*j2n{@Q<KI`@;8DBrF8p8!dkUPw*DMHc^#>?YkZ@;>4ygE_R`wt@02F&;^h<-g!<XF*?jj;xOlilO&@c#$~;d!m;Q`rt#x-3tZ`<ZWL0UaJb^bHOxF(hGQ_^1;f*Hm'
        b'?GBHqVnMUpj<g$tW*?AJGegUnWI77wNIq+mJ>XXLX(iYOJ+?zr6DuuHlAl(L!38h^cZmUQ<Va#9eTT=K0*rFKazj!pcmDE;{B^p`2!}G`PBF)(g;N|n?{1<QGLNEPM-l8&!lgxRwB1<!%)F=`yNI=uy<bvexl}a!Y~p-H1mK^+f^gwfma|Y%cRuFaB$p`}hw'
        b')`!d0xL1MmM_Sz=PPdY(*#79Kq}99E;M_*eAQhc61$es|LB2cSn1Z<8R0dH8Fk?aE7Q}{1PevHIrN8$mgCPoMw5cGT}BD#@W3j6FOo}p4p)kjHK<aG)UuR+BHP8L2S;55-8%d4*U-&;5Tsvff>!|M>2D5nXMPjgyo#%-12-^lQw;p6t$IW#J(mjbQ@1*wf>&'
        b'3BD>WsEpVv4AC->11dLFibw>=+e#TKwT3Ro(xR>TxLqR0Sgkpz<i1I@^<4o?(htI$^GGaAk{oMCFfBkZf6g;vKa6mniYr5b++B4SGRTbJY^p8M;C>FcnyX)G;g_oPj{P(A^t!xf?%-{D>8mj)bG+n}@r(eTLznmWaRRj=gqvtn*l2M;yr6Rk}|D85DtWJ3L5'
        b'd_mHg`=~{oO|vq59|!8cc{_C_G#Q+n#i7K@B~P7Z5F`yo6Ru|E==R8f{mRpJR44Cuy#<&ISG1D(?q=<hQ{Stzx`nb`m=AurWSyP`(fyi#?JeydLg6{8FG3EM$9;-a_sIzS8h<31a<w+e^P6q-b@Ztc~$L<wXov5QsoQ{`@Y{jxE=r|pzDN!$%W1VKrjL2q9p'
        b'X!lWyBq5KVQGJ_~2MWr{|_F}g3q4lntT;<huXG|r#1PeRr&xS!hmGcY~b1O2hPn-uC<T*aROdhNLG?V1bKUWZ!cS=QBYQV`PG91!Nq|AjX%wS3AY%UG|4w7hKt&^#s90kYYw9RB~s)xR2rt19Lx^pE8u*b?mj^9PAb{bw^(Kid*)dwYUVH^}g?o~&FXURKhb'
        b'cU!t;Ev`5dCw44zoc9Ba1ECdq23!iHbzz<V-n7v*`#W}hSS0wKWstSXAx`)0Fy_~=;t(Tm)?z!r-TurR0`-IDgKy)fqj#ODGk%VRQ_}%UuB@sXHN5o=mkzNMakIsC!ANjot~=08H$1gqP`CNLgwTYF=Em~(En^7h|M&fdKm'
    )
    raw = decompress(b85decode(table))
    n = 2749
    stop = (n+7)//8
    mask = int.from_bytes(raw[:stop],'little')
    count = mask.bit_count()
    check(mask>>n==0 and len(raw)==stop+8*count, 'table')
    planes = [raw[stop+k*count:stop+(k+1)*count] for k in range(8)]
    nonzero = (int.from_bytes(bytes(row),'little') for row in zip(*planes))
    codes = (next(nonzero) if mask>>i&1 else 0 for i in range(n))
    stream = ((x>>1) ^ -(x&1) for x in codes)

    def read(*shape):
        if not shape:
            return next(stream)
        return [read(*shape[1:]) for _ in range(shape[0])]

    D = 100000000
    # Head 5, transfer half-width 3, central support n = 5 + 3*3 + 1.
    n = 15
    B = range(n+6)
    letters = range(5)
    r = read(5) + [D]*17
    check(min(r)>0, 'conductance')

    def family(skew):
        rows, tail = read(5,5,3), read(3)
        check(not any(rows[0][0]), 'vacuum row')
        out = []
        for a in letters:
            mat = [[0 for _ in B] for _ in B]
            for i in B:
                row = rows[a][i] if i<5 else tail
                for j, x in enumerate(row, i+int(skew)):
                    if j in B:
                        mat[i][j] = x
                        mat[j][i] = -x if skew else x
            out.append(mat)
        return out

    K, Y = family(False), family(True)
    u = 4
    C, F = read(5,5,u,u), read(5,5,u,u)
    R, S = read(3,3,u,u), read(3,3,u,u)
    extra, rev = read(2,5,5,3,5,2)

    def bias(k,l):
        a,b,r = k
        _,c,s = l
        x,z = extra[a][b][r][c]
        return 2*q*D*D*(x+s*z)

    def prior(k,l):
        a,b,r = k
        _,c,s = l
        x,z = rev[c][b][s][a]
        return D*(x+r*z)

    vacuum = (0,0,0)
    check(not (bias(vacuum,vacuum) or prior(vacuum,vacuum)), 'vacuum')
    colors = range(4)
    masks = range(16)
    adjacent = [sum(1<<j for j in colors if (i+j)%4<2) for i in colors]
    slots = [[(x&mask).bit_count() for mask in adjacent] for x in masks]

    def birth(a,b):
        return 0 if a==4 else max(2*(b-a),int(a==b>0))

    def label(x,y):
        a,b = x.bit_count(),y.bit_count()
        total = sum(slots[y][i] for i in colors if not x>>i&1)
        return a,b,total-birth(a,b)

    keys = {(x,y):label(x,y) for x,y in product(masks,repeat=2)}
    edges = set(keys.values())
    triples = [(k,l) for k in edges for l in edges if k[1]==l[0]]
    outer = {(a,b,r) for a,b,r in edges if r==0 or (a,b,r+1) not in edges}
    check(all(0<=r<=2 and (r!=2 or (a,b,0) in edges) for a,b,r in edges), 'labels')
    cases = set()
    for x,y,z in product(masks,repeat=3):
        moves = {}
        for i in colors:
            h = q if y>>i&1 else p*(slots[x][i]+slots[z][i])
            if h:
                t = y^(1<<i)
                dest = keys[x,t],keys[t,z]
                moves[dest] = moves.get(dest,0)+2*h
        cases.add((keys[x,y],keys[y,z],tuple(sorted(moves.items()))))

    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))

    def mul(A,B):
        cols = list(zip(*B))
        return [[dot(row,col) for col in cols] for row in A]

    # J and P are scaled by D and D^2, G by 2qD.
    L = [[r[i]+r[i+1] if i==j else -r[max(i,j)] if abs(i-j)==1 else 0
          for j in B] for i in B]
    J, P, A, G = {}, {}, {}, {}
    for k in edges:
        a,b,m = k
        def block(Z,H):
            base = Z[a][b]
            if not m: return base
            check(0<a<4 and 0<b<4, 'surplus')
            tagged = H[a-1][b-1]
            return [[base[i][j]+m*(tagged[i][j]-base[i][j])
                     for j in range(u)] for i in range(u)]
        U0, V0 = block(C,R),block(F,S)
        U = [row[:] for row in K[a]]
        V = [[2*q*Y[a][i][j] + q*a*(K[max(0,a-1)][i][j]-K[a][i][j])
              + 2*p*(birth(a,b)+m)*(K[min(4,a+1)][i][j]-K[a][i][j])
              for j in B] for i in B]
        for i,j in product(range(u), repeat=2):
            x = U0[i][j]
            check(x==0 or ((a or b) and abs(i-j)<=2), 'C corner')
            check(V0[i][j]==0 or abs(i-j)<=3, 'F corner')
            U[i][j] += x
            V[i][j] += 2*q*V0[i][j]
        J[k], G[k] = U,V
        # P L = L A^T, so the reversed prefix must use A.
        for out, matrix in ((P,U),(A,list(zip(*U)))):
            Z = mul(L,matrix)
            out[k] = [[D*D*(i==j)-Z[i][j] for j in B] for i in B]

    check(not any(G[0,0,0][0]) and not any(row[0] for row in G[0,0,0]), 'vacuum')
    survival = 1-Fraction(sum(row[0] for row in mul(P[0,1,0],P[1,0,0])), D**4)
    check(survival>0, 'singleton')

    # The first n rows of a two-factor product need only the first
    # n+3 intermediate coordinates and the first n+6 input coordinates.
    W, left, right = {}, {a:set() for a in letters}, {a:set() for a in letters}
    for k,l in triples:
        a,c = k[0],l[1]
        # Individual factors may be signed. Products in both orientations
        # must be nonnegative. Column 12 is already in the common tail.
        for result, front, back in ((right[a],P[k],P[l]),(left[c],A[l],A[k])):
            pair = mul(front,back)
            check(all(min(row[:13])>=0 for row in pair), 'product')
            if k in outer and l in outer:
                cols = zip(*pair[:n])
                if result is left[c]:
                    result.update((v,l if h else None,h) for v,h in zip(cols,back[0]))
                else:
                    result.update((v,k if h else None,h) for v,h in zip(cols,back[0]))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Lower-bound each x dot y/(R S). Round y/S down. Round x/R
    # up for negative multipliers and down for the others. The absolute
    # bound Q*(Q+n+2)<H leaves room for one packed limb after biasing by H.
    Q, H = 1<<30, 1<<63
    tested = direct = 0
    for edge in edges:
        X = []
        for x,d,w in left[edge[0]]:
            t = w*prior(d,edge) if w else 0
            X.append(x+(max(t,0),max(-t,0)))
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        tops = H*pack([1]*len(X))
        rows = [(pack(v//R for v in row),pack((v+R-1)//R for v in row)) for row in zip(*X)]
        for k,l,rates in cases:
            if k!=edge: continue
            c = l[1]
            add = mul(G[k][:n],P[l])
            sub = mul(list(zip(*A[k]))[:n],G[l])
            z = W[k,l]
            moves = [(W[f,g],h) for (f,g),h in rates]
            # T has denominator 2qD^3.
            T = [[add[i][j]-sub[i][j]+sum(v*(w[i][j]-z[i][j]) for w,v in moves)
                  for j in range(n)] for i in range(n)]
            T[0][0] += bias(k,l) + 2*q*D*prior(k,l)
            sparse = [(i,j,t) for i,row in enumerate(T) for j,t in enumerate(row) if t]
            tested += len(X)*len(right[c])
            for v,t0,h in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
                if h:
                    z = h*bias(l,t0)
                    y = [b-z*u for b,u in zip(y,A[k][0])]
                z = 2*q*D*dot(P[l][0],v)
                y.extend((-z,z))
                if min(y)>=0: continue
                S = max(map(abs,y))//Q+1
                digits = tops + sum(row[z<0]*(z//S) for z,row in zip(y,rows))
                # Unset top bits need direct checks with full integers.
                flags = tops & ~digits
                while flags:
                    idx = (flags.bit_length()-1)//64
                    check(dot(X[idx],y)>=0, 'pairing')
                    flags ^= H << (64*idx)
                    direct += 1
    return dict(rate=Fraction(p,q), survival=survival, pairings=tested, direct=direct)


if __name__ == '__main__':
    print(verify_upper())
