def verify_upper(p=64, q=125):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    A little-endian bit mask marks the nonzero terms among 1999 integers.
    For these terms the eight byte planes of 2*abs(x)-(x<0) follow, low first.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[5,5,u,u], R,S[3,3,u,u], bias[5,5,3,5,2]. All arrays are row-major.
    R,S replace C,F at unit surplus for positive nonfull row sizes.
    """
    from base64 import b85decode
    from fractions import Fraction
    from itertools import product
    from zlib import decompress

    def check(ok, label):
        if not ok:
            raise ValueError(label)

    check(type(p) is type(q) is int and min(p,q)>0, 'rate')
    table = (
        b'c-rk$X&{ts+rIC67RJ8K*coF6W8b$-A%#IAQ4}GvD`hQPNtUb?vSf`&k}YIOJRxgkOC-rsB1=ex*V^0jyx))Sdw+dD9QQK!ah~UOUgvRM*EPIrJ81m<1p?DUUpFtl=l{E}y1}*oBfbv(^ZL)2TnGqQ1%R}D05Cxh'
        b'0Qc5u-a4&a1tuQWuKt*$-=xC8Hr;xy(|c3^u;JaZZPL8Ir&^}~o2>_v>R}-)yup~^5U!{p0ViB8e4?<#!>=&wmC!3w8r2KaO`oHcv!AMt1trI}8<jB`iJBkuvi0lJauLt&6#b0kA#1fdadfpS8};-Uivq!M>Sf}#'
        b'U$`ci-s{eMIolO?GiV~MK{P`?=yQ+lTp^`!^o;qhG^<Kwr%I{|V?`4U=KXUjPR5DBv1yocjSrQwedID@Y-d5y*&lNb{L5Lk^1M_x3aLFrV-x+~v`AlzqWjuBlpHiCEJ96`^na;-cj>-yfocyDF!S-pc0JtVT$`}g'
        b'`9365*x82Tx%ni+uU@QNwLSi4W`2(Z^TjImQ!I{>Y)8vXCa|dm9c^gI#Tt(Q$|`64+dj2hp(1;1TxAZUsas!G_+_R%Fug<Uvr&8Zd0w3(bISTdky+v;UL_<KI+*fib&r*6Jx=+oVZn5J3saG*j9ENt;ekTLnru`E'
        b')2dY+J&7ZE@KoCk-+&~-$I`p$XZu{I#@5L2=Jx|)H}s6FmQ4h(MLpTJOqL^-arH?aeMZErsVOV6N5GiwP<2yy*CdDeH<te7r}E<qmwzsD`rkP=0Hqo!TZCpU@bs%Wty)EAHr%7y=ZWzdI(?}o1?{V_cK<9x`^sWx'
        b'FS9IjWKGFRIlHdFt@|^V-_W$eqBvG9)}UwEy5ipqokHkBlRLi!n<U)%Wh$SI?{iv2{diYWvlf$9Leg|YmER-waqIEcMm9;2GMoIv?=RN&bsyxX9jEKo4{@U<M9K%ABsiU+znWE{W_&y`^>x6(?i1L&2-m2IB>wQR'
        b')X&e4-S=3C!@o(2-cK+)s`)9rTg#t8&|OinJ(G>%KC{)@BVFtTdf&?f<;*TO^!8!;ZCu=qGW7>!RS3aW%i+qZrA4yWPw=1b3Kwu+vX+X`HWPhBh>Jb)kfy`lyVv~04FtORtk`TPE^D-zJ@I))r9zo<gVbGF-@Un*'
        b'^P&ME$1-Iwzj(uMB|}j_gj+(kxJg)*`i+N7XNmQSVJYzkKkR4Eav&~8z>hbJeYL-D@67))T#%Ym*ClL%@HIu6de0z2{>^B$EVe0;FTTQS_^95MqQ}GgITFhq^Iy->3AGW$I``jf@mUk#2Ns7utDb5@95nx-R^a1Z'
        b'Tw=N!UG7BxV@BenxURxXNnCtq$Ln7_b+>}5_dQo6pXRtA;^K5}yiadfi%mJm&4FY{oxysmOcP@sBpRZ!QskA-AGF8gy-|U!a-O~^i>b&sH&?+boxn4WzYJe49(e1yfHg#>IaM+a71=mPi5Z?a*o8mrwIX(1lrYD6'
        b'Aw9M4c3VrPo#lKLA~KY+{#FtY<++se9bw^cyR5P2n*Mp3{r;&l<99~ixje3bMvh_{MP9C*AA7{5ZC{*t6KI?Knr`!{IIDMMnnEF6fCYUdv-H44rJ~S$hnot9RU8F!&&x|9debV!UOb#uD-myHF7u+3n7xxYZxbqm'
        b'^uZizo{JU=TuyFq6}{_w%oGw6<45!;qO2|^K2nRS&d8B9`99R)ueX-_Wa&tdiPnP8-Y<a6oSo^f1BZ`>vLeFXHgp(z8(bmyFUbA8JIgIj)Iex{qHz$j$}5OYq_p#f%OzjT_fI)>PMrXAj-LhnOZ!j9F)Y;ImG35@'
        b'!N+c^{d5*?vj*tdC8^>;wREe<A6D0VD@J5I16Jfy{0EEey8~pFmzE_}N)@C0$Ms2w*Mew<g~x@(iQaKRcRCT0Rder3dakm!M7Oq$9#*b+L_VZiX`LiBs5@Z!CL&jjQz-bGJanCT(jvxN#2~_hRr<SuyjW0#xq>y_'
        b'4Oz%9?HL6kiksH4<H3!y9i(V6M-j_rDcEsMwaYJMrYI>ctF;O(fL?p$_Woj)nU3LFk+h`WQ}xN?c43TSqL;Ssz4DknI{o!r%-ExDx%NDM5`*MEOUFZUVKgn@5381=p2~1mGWm{Jbu`w}76-nBy&2$l5$tgI$w2x{'
        b'bHrwuS5fEscf!8U%~`yGPdrwRtdaU<3q4et<Ab!k@r(KSlz~1H4ea?Z1%pBNy6AY-x&89c;kJ|FQO`%-YHITHx^b>Bv(xpD0#=JCfaQLYC<#;3{x)NF^})2wv6F1`ae=B&6H$JTgY!o5p^OhHV7%SS{#Uq|7rGf3'
        b'X+`8TE*IJs=dxc)6>23K{QNM5JIR>Kb2Ln`#piiMQp!6P*M9da?S;Z`T465d1S{@jg*L}ruskjbzTh@M5A&V=rnlcj>3O<MaD<C##y5+KtY4N=DyE>4IaBUK@nYV_RE;+LomrV<{*c%EZw8<HLbQz=O#@qQd>bew'
        b'Ip@Lnf^+1(e8zkjpsLh}#PS0nmcrsc8s%A3o+ZE39OD>FAA%twmhXPi1Ku{jFfT5fPN%JO#p<VDFKw$wK3!E*1{Mp={l1!<&u1tdtf<3&i6QbBCHN0HU+g*Sfa_UBy)y~RZ@yBZ>mTkklxPrl!90ee<8<{(NmpW+'
        b'jYF`lZKv~PE{x;sdk5RXN$thboS!O6F{jpC%sbtgu^M3k{q}0E7hDUYyXhYpA7g)EmvH_}az%%zY4}*EN~8vN^5|i{nNS6JthM;k$9wQbi3zDpjiMF@#apQk$GZUf*+s3R@*Vet$X>DHWAPe958hf8R-rJB;rA!B'
        b'&R<txZaxts7+0qc=X{yv{>6gM%Kr_y`$%Q0$xUa?n}q`3ufD0s4Y78J_N5vvo2lavqMh$b;<&y?b2<AAy3eAf8W!A7Q*u5(!J99u5j%s9OD~1V4-^DU;=*TS&=-Ey35AtW8weNkyM6KrH@zDFCC8lIB*5H-vP4@a'
        b'x*A<_aw51r^?dooMSBIWq<mPK+^e1mj-`7Hnu^wm(g~+lq_`+!=@+~#iyW2HraMI=N%mhx=3>@5Ce9WoC*7<{Zb<ofihW{Op|2oND7&<u&$ON;i=~)7$2HmV8119zmr@_fjrUFU{h(`{PgiUgR6jJG$VE47<dF1y'
        b'^1vs(cW2fPXnET;#h)2RemHKZQkB2<IEAM3`J`FqF(<C*L-&mjnFX4aTxcuqD|fk4^GURF!84ay`j_*$35&;alyV%gw<RUL<9loDw64wb;aT{qa-hI!5nO=xU}V*UJR_QCKL;WcvFv}PG2XvL?!-m#3M%0|d9VIh'
        b'`HT96wB&@K{xydo8rl;nSEoH)U6SWrdf;Ch(^MT#Fm^XAE$1NYEw3q^a$b9c^q+m}T>2$_0PP|8PWT8HZNyT6=&5J@W3r?;3D}xyL!+a^(K9uN&#~Tazi!zcyg#OI=msn{4E>~6xSYT1i-;2sXH>GyZC*l=*gLq@'
        b'L_e)p9DW4jM>FYj&R1FHl1byJoYe8CaR31J#mg1e3~-{fCwOx_QGK$#6vDCMg8J|B_9xipv-$FUY+rt8TTAe1M#iEl$7P?gxoU8|mOqjMV{#m&3cW)P@HWkAjW>6+>?FE3^n8EZz>#zPZ764ZZ!J)-YqVV0KbyP|'
        b'*$n8v8hwpulUvEC?k1r8%O2eS$<dWN^{T$<yS^I_HMshOe!j@mdg9TwJn<LjPM>k0H@N8VrQ*obS}V&}7h7(mW}~&r6;@qtw50w}!#|ix)naF3&Gb4;RI(Lpx`%QcUPfII&xnurEc!JJR4B}qEiV(fpUGIT9`gWO'
        b'k)I;nQ{43=lVIHK{k4-cH_X)8kHE|u^2r=vxzccMaR^4--~fVPlSFRIFFeTSoT*u`FJCiSsC6{P@qh)JqVUDr*0Q67*r`(A<`X<BVm=FYJkGI8?eqbj#&{JeubGyrR+m_#&$kDyh$K1pOAlsgC$rpF^DOKnm6guF'
        b'p%3@68_dg3nr)%24<@mABu;sDzwnG*sAjASQTeI1@8;V%?Uc}u6^vEkDwp>Mrnq+d`FeKbp=-lc*dNst2_wph-gCFu8p2gN{nVuRn1FZEl)wm%UpIjG{`S%Hk+-RUcaQgFp!Ou#E2F8KAY`D4dQ!!qkq~Lg59&f7'
        b'?+3)lNc_CYMXnYcb?qmGc<MBzCrGJrXi~V#MBJC&tj`kHABj9!?P|<M;@q25fb|VV8O}dRy<3i}7N6HSKPi>Nzv6Y)8sW~M{R5%+>^x`bcSwjU?gZr|-I*>Lrd)cKaaWiag9(L3<UA$nINu7XqbXP4GU3?Ro~93M'
        b'VRg~|ET=eHQBVaPLCJ>N!XM#-d0><f1U!wTN3+s!u-^N`jMWuh{XBpSP{J0K*;X&AA3J^PF0Ca9U46m7M6MsM)B2<!a?aS0LQ;~lW;iJKYXEcGpa`6TMCd!LqCoA6^yQ^N9dXsD%joBC;-`IxCo}!DkdbDUXFGno'
        b'f%O6vZ5^d^R28^D#XrShSjo0B$b!Cvd#zk_LdCD#L*ejhqX$#Qm*j6l%h&Pl&3Q(uJ)unf6Hiudiw%q8y|PsHc7=WO|E6fC%8wtErdL9pV=MR&c#nzWNR8x-<>P7k$Jr-)rYq82Ent%+yi4gs3WCm*!zoN=kUH-;'
        b'ZIcG#Vfqhit%4xWn>>oyH3RkP3DPd4;{oT6U|okZ&*8_QuW4pN3N>$CV~hwRliGlSyl%5bwbXUXJ*2SY1G6tMnPtU?=9dDnopTB;sk!6ur#XzFIm;%eNhz5PQ(t>24U%7*XNgnFIvu8CA<LYmPmIQ^??n#^X7-BO'
        b'_ykU|*^TvyEX6CbSJMwVUQedOXA^(Yo)L;gM$}bnK>RO2#fRMj9^W|##(B)W7zZIVV*y&3yTam3#zS5$_|$|T66U6Q>}%U1kDg-HozQEHxPTdEHw(op&)oFu=OGHVx~VyM5FVTL8NMK>$mUK;IFr<6P?+~I5+GbG'
        b'qA5BUmdYaZlaCLjq)ITQfnHexhB78}Y~~JxJ+|Nv?b_^Rn1s7m$o^m);~_5}*3+U`;rEXardpI?>9CWz0b-tdAOj%>K9KL%$EByr>@Xp~yoS20adm8n-XK`sj)zwTJ`<`lROdwAdrq2)(*os^7Jd|+?W5-9$x3|1'
        b'&@d@c^l9?(p%u)>7i^JtfIDM;e=Xg{aQb)N%*Yqdpg+z+F3b_}ZK9bsu*+j+LeI#Gl15u;>{H*8qRpjyDHOlFkxrdivUp1B=cPZ216wYJ%DGU6m_=E$(mmk*#UUX%CephSjLkh$JVGhXN;DjgmNpYG=k4;tJQcLL'
        b'#efgSP-tr~n#|ryOIoIoq+b8mg>Bp*009IdTmUHwQ=_J)rI*F=X|eO^zy)})+&WB1W>z|wj;@+6PMlHz!qT!LXsNlWl@7?l<dO1#4xWtEV$@R7VP{9MP%tBC31VnDR&F5-hDa3Aq=ezAbZ{yF7oU!rE(<$`%&aU!'
        b'7Sw_9@Eu^$p<@KtxP>JI<o0qg(=!mHq<EM~s(7*>CAAEd4ij0E9goAo8EG_7R1&-@N<6Y83JyF2nO#&zn}8!?r~n<Zwlo)9Qb|LHj!B72g^sKPlCi45x*UK@N<d2xNkc;g2azZ`Y5{o>84*ZU9wx!YA*GBV5ckUS'
        b'(bB4^k+k9BvS=o8K%0fAAcX*A1l4G0sgOBuhYGFPX&@XGfCT|wIDkQbT+|Q_1@LZC91X<(2Nh<53(-M%3V>&mieixB44?pVo37tT7=Qu+3IL#3f5V`4O1VQ36fhM0-;@FgM<M?mj6}exC_t*;-gRaFCBTiYY`oWh'
        b'KxoUfzU<JZ@$Z2ffWXZt=<g2bZw&lLesIUSo)ubuz?}&2pV|MDf#9EsK<IbHoB6;$1EB4?wk+Vf69RYK&{mb;?`YUo%^OzOrtse?AP~MW3fwYo#8Utu0^B?ch;<tTq5wG6MtazGVX)0-vyB@iK=AF#)@Ru`MKJJp'
        b'+cpG%o9%_R1%R8fHgbV5@SiKQnFa!PRDi%A@_`+Zn-sQ{AHJar+8VPX{dc=|R(HD<|Mq}eM}7U?E){^oww#;wZ}(_(TfpI4E4W$z`Y#*;w<T<4hHtLX?<pY=+Sa#afo=3}-4BCrap?E%*eT>sZCmXGcWMUz*f`)H'
        b'>%PgLzx%-dd3SD15BojKraEY+d+X{qp6&0Ad13Hv<*<#Cp{=HEZ|KeLfLr6?(AE~)7{9rjb_#_7zhgIB4gp)mK!2?6&I<nbCwLdT*u^e(v5Q^oVi&vE#V&TSi(Twu7rWTSE_Sht|5x}Ix=S;Y'
    )
    raw = decompress(b85decode(table))
    n = 1999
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

    D = 1000000000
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
    extra = read(5,5,3,5,2)

    def bias(k,l):
        a,b,r = k
        _,c,s = l
        x,z = extra[a][b][r][c]
        return 2*q*D*D*(x+s*z)

    check(not bias((0,0,0),(0,0,0)), 'vacuum shift')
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
                    result.update(cols)
                else:
                    result.update((v,k if h else None,h) for v,h in zip(cols,back[0]))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Lower-bound each x dot y/(R S). Round y/S down. Round x/R
    # up for negative multipliers and down for the others. The absolute
    # bound Q*(Q+n)<H leaves room for one packed limb after biasing by H.
    Q, H = 1<<30, 1<<63
    tested = direct = 0
    for a in letters:
        X = sorted(left[a])
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        tops = H*pack([1]*len(X))
        rows = [(pack(v//R for v in row),pack((v+R-1)//R for v in row)) for row in zip(*X)]
        for k,l,rates in cases:
            if k[0]!=a: continue
            c = l[1]
            add = mul(G[k][:n],P[l])
            sub = mul(list(zip(*A[k]))[:n],G[l])
            z = W[k,l]
            moves = [(W[f,g],h) for (f,g),h in rates]
            # T has denominator 2qD^3.
            T = [[add[i][j]-sub[i][j]+sum(v*(w[i][j]-z[i][j]) for w,v in moves)
                  for j in range(n)] for i in range(n)]
            T[0][0] += bias(k,l)
            sparse = [(i,j,t) for i,row in enumerate(T) for j,t in enumerate(row) if t]
            tested += len(X)*len(right[c])
            for v,t0,h in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
                if h:
                    z = h*bias(l,t0)
                    y = [b-z*u for b,u in zip(y,A[k][0])]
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
