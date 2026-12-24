def verify_upper(p=21, q=40):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    The table is 771 signed little-endian 64-bit integers, with scale D.
    Its order is r[5], K[4,5,3], Ktail[3], Y[4,5,3], Ytail[3],
    C,F[4,4,u,u], R,S[4,u,u], in row-major order.
    R,S replace C,F on the final four edge labels listed below.
    """
    from base64 import b85decode
    from fractions import Fraction
    from itertools import product
    from struct import unpack
    from zlib import decompress

    def check(ok, label):
        if not ok:
            raise ValueError(label)

    check(type(p) is type(q) is int and min(p,q)>0, 'rate')
    table = (
        b'c-rk)=|7cGyI$Ko78+!TkV@uR8A?QmN@Pr=5}7KBq9Q3m$y6DNw38B28A6E+4TcaxlqgDMC?We?`+RAC={@fsaD2IcYu&?j5'
        b'7%1j*|uzmQw?ZfA!3>~9d_H;$@dYHEsZ<bNXy8YTWP7R<T{(&WQGkh`PW~{$1qis3PPe52DX-LCu9q253Oq<A;NL*4U~i_WY'
        b'15JnjC9F4y(0h+Hw$L!l9ot%u68ycIPaQ!7ih6bSVqs#M!>kiJT)u#mwq!vjia%`nPS4Lcw!f<4|)6{8~<#J8BYA=Peu5#!Z'
        b'Nu%5&3zE<z$x&sIO*L5N+>Dvm?}LPq&{H1{l~kQ?ju4K8gaq@zSZX#%)OTYgs9a8roGneE=`u;X!fP@4x_js3ScJ_6S@Z?&U'
        b'@Bq84xuF$dou9~XM&@V9xVX5EUeB>x0J^mZYbA<>Q(Q*80u!KS~mics5I1-}E6e-utPl!&aa7{aK-TdTY_%{$j8THEv;DY^v'
        b'&!yFbLdXj<rIZDP{92PJ)C^obifD}0Eb_OG<2I8bL_5BGKMQb;ulRlFwxW>N(q2wnR6>?tFXd5?AtdZc(pnb-3b9x>Xszl_$'
        b'Urnrd1f9VF6B|wd%*2vn(}+3js6WSiFtzlRQc5_222o=MNtt*LA@oJG4Y~Eqc5vZk2*uh>_lO`+;T!ToG6Je#(2*QwHT&M64'
        b'K&6mob7qT=dB`4`li0*vXgc+q%W%31NE~w54$gA^rOr4UcjX(tdE4tAHuuB@GW(@DQ?9^_GbV`hRfh8W)!la3jkmlVN8y<|<'
        b'{4e3l+i-|V4J$hvShsyy=k*q66=kO_Ge*SYhoC1iWSm@Kn6A@80HC?zZ+MB*lUT%`sf4KgyCR6)!sFW$ZZ@%V!SL{0Sw39_1'
        b'ENdm7dKL_X5vJzsX(HW_4NXX^!s%$6N9phTYoC#cxC$9_^0#~w-d)`LiUdcW9_5*NFtq83jT208#WoAZa5zm7r{4))Fqy+nj'
        b'UN8rr8UypnR}oTLBd<7u`CdzSs+Vp|$gAh$Z$vPU`>y+?JAu1FGsC_TxDC_IH-%AuQ2RRDR^Se*Dwh?mC!|)-cfKcZ*|&zv^'
        b'#Zq8*YMau)O+`v&+siR%&TBRAsjeEYlR)sz;EXBnoES$2=Q8YKCK<NdM1+=Pb~<Uv%TG%4ctm^rF~T3ZtG@~r~&Tk%M;~wY='
        b'kuF8Xq19uHpxchx)+HQTA}n1#bVV-o35B<w@|Bk-~oU#V46k*iVc7nmxos{{Qd)|Ni6Oq67M6=2JA<zw{R^kHtoScQcR1bWi'
        b';Lw_RRM36&G~PyZxW%stv)yHt~?8Z)fx*~K-6XK1vRr~8NBGxBo!sNjKLG@7<v$o!sJ8ZF!U%e%li8g1^FqU3I<Cx36VbjEr'
        b'3Ws#V}{*y)<;I3PF82Kb6n%!1sh%>s9eU}pCLxc78=dr)(Lg)8<;I8N8?WK*=XhV-U#pyWgtJcrsVt57{_q5d6BClMHKhrI+'
        b'n@g(E&iq58<t2@Z&I0G=Kv>K})V=o<n_nE(M+y$K9iFDq9DmR8-ekb9*qvbd3~{6?m)_K3CuEqrHWSYR5zUYJBn`a#9R=d_='
        b'l6z3#@3|__p!}TmP9J{pBK88IOAS3Dj4es!@hZ(N9AGk;i{0Td?@andAU~2`oOJ^%2AZTet!598w&<}#|qt}l~@-YncDXN^8'
        b'U+JHp&0R{DTw{YprMhJ=c3F7mr(^u6t~=hrGuBZFg1PAj%MRgkB8arN_XN+6xoTnc&y{c>+2k=<E9{!|@>udH?CYnH7t;7T;'
        b'oi83RYY#eV(*^k>*oq5V1ZEsw66R6_6WWZc&U|K~DYp>v4OyJdQ(Gv#lb$RCeiy+&UqMBTfuVZTkD`rteEZ>IfdT!*;A+`2v'
        b'`z%?~0&A-Ede|~+nkRbXRR9>=wKJwRCRrgsE_pOWWraBeyr)Z^nstfR1-(BnY2s=LBIB5>_>*Cyi-wXr(xe-?~i?~P2J_!jy'
        b'9=yc7rvdsOmo9dDV7=YG{EsE1TG;D7!mNM&v=npFuYfP%;+m-}kjw0ijwnE?=Ck^pLA|U-zG>;GD?9V&hFtLfr%_CR8}?bs3'
        b'T~WX;PL2>@T}d)iz!FQ(g*ps+XhkHnE&tjXR4J?I<Wm)FMg%9uM_8{VZd<6`aj$g;e&-=U!dMaXM%#h|N3jU>3x#(57e6_`$'
        b'>BcQo+cj^D;yK_q^*@_eH(W)wh>eB9G4secx)3H`7e_J{9N_6)W?TQNLSjfOj<Tk7cA!&BHv8`%)hlGT>X)WWDKt^bI)JaUT'
        b'82RIxK;LOym2bgBCEbEg!+cNyo4M@!KsnV~O2pLO&Mfxj^*_E9<B<8aqYKPI66t-nvW9eU5XmV{5hHD9+Y)&X&qch^xvA(L-'
        b'&xe7DjGi9t>VTL%*JgFn@$X9x|WK|h>e0n07(+c&z9%SWEq@T;*r!5w8{Ppt>ZN97mJo%MZjZNWSc{e-30eVeAH$gMxznUps'
        b'EEo78g;7j5CTO(isqpG@@baFfWqv*b|E2~#6`0T$Z}Smf6~yr_D=YHj`0w9=uD3fgOu#RdDeb5B;QNLIq2XZ$Jx5YH=LYDn4'
        b'MzkfV!lUaKOc|z`FG9>145fWfPYzbawhdSCjo~vik#{E(QB>TfP8z3sQksqFG=tF9cD&e-pc*H6?K(L%fy`+qtS{NtG4sPKe'
        b'$!v!!OiVf5)Y7Ie4>V@jBUqkb=zVA?Fb9`HnGP3&hK|vN4drJS6L-xWu4uw$*HEL*G9OX`6k*94KGB?P?M4y?);3B-kaa5bW'
        b'<^=*yQcDzypl>t1|sts408(zfk@K6s#F6Z(A<9p5vulLc{dnfhK$(x0o=Q5j$CvpjsdzzTlqcXJByvx3xJ3IE!TxNB0IytU!'
        b'~jL$%94tPc;5=({<mqYA+#u@te-s9}yNuIy>oiDw#czJPNPYFbGLf&ys<mQKb(^g8O&%d*PcMT8LpP0RL1t1&jb>hV!$z$1o'
        b'XNbcxz~^s)bCbNn_)rD#jkgb<48uN8Sq`fp{7-rgxFLO-2y5LnS<E%tE;ob?d8@QMo#Vm0L`Qrq9-v>rGSwfyK`s^E8pnyb7'
        b'HzrYA_*Qfc2nb<Vb`%}?3BbLjdn&k)V${hjkb8d{<TW*^3ei6<r?_yI@;2wP5&-t6Nu}^{>b%H|9d?*l^X78!kq3*zTmS1|E'
        b';cHULAyd_C>x)7e-t~@lX7oxZj1kMe_BKm#4W@OgZ@A(y(Nr6FiZ5?PVni`=d8bh1#QTft;y7RhXw9SBzRP{O6qrBd37(TcR'
        b'O(HT0n$wLb3x-X2-%t~B(2eD7?iDZZ;;zfoseFdyIhk1b;r@qN7g@Ij3g@VoHDEBPYyT(?Ws{ep}bi;9YX{@K^`x4I}Gap+V'
        b'71#@e<7no0j-v5jnM<DXqxbPH99Q@mZHN-4o7u9tCZVLKetmz&jiG9P9_BjryxBu<jQEk-2_qFUp3cdes*9++H-*``^*Iv|d'
        b'!R(KvDEhjMX+1?1>s9xQo=t!+FRt*^P=WK5*RJpz{3(Y_(#D}rDY9#<!+cYXUzI5UuS3<iqz(Pswk+(nBI2luzh@OezGKg6f'
        b'0{7Ag6WNqtr6$5fc8cDv5Pv>oIQiSi0?jdi$0&}<g{CBk*}RcG>Jf7)HPSQ>F3qDsZ>M~>q^#2!5wgHzUiLA1iw@x?~{|@TZ'
        b'+74!gmnMI)Yz}9d=he&s&<p?lRkSVH)<^jU&3aAzutAXgZ>A!d~x2c%V;n`cM^v`TV~1j*p(tE@{_etf+TF*1>W;_TQ}N*z6'
        b'Ae>FDS^_=dQC>CH!`FxR$6uWsmoXQs>iHZvpf>=qYJMZ|ZSa$HLPKHT816*PqWdS#Bs`Xlg0?f&Ci(eHSgWm6I2YYgO`L7Ql'
        b'&d)K(SBX0dOk#EzmpDDdDO20=}txL=IgWTFz{51-B*<F6{=`^Hkf81Mp^t(^su!bXep{DM4{Ve9Nr*}Z|KJdr)a4FJx-}L^R'
        b'K`HE4ENyp>Mjb(a9_Zj_AYoHBJ-Z5cDhK)e8!!)ntP#GO;BDhJ-OUexPvy9*l#F^q%Em&O&{y@Dj6_cC`<M2wI*<673te@WA'
        b'zlObNf!&u^??3^&{*hOY^V!u(2v+jZzcNuQ@G<7n+p7o{~5i%gZ^H`7Zg?@FCJ>!u}b)_kCAff#eTtJ(eQIv7fT9EYr=jF--'
        b'>M_i1+e^LSz#31C{%!Khd`@Jbga&`?pZk$3Yr-Tog|=&H}#%SvCdtVBOryCN>Gb8`()2DX3?#Va03@@{xNIRjh@6M-T5<kDv'
        b'R*$ai#ZIr^0x-Zx(x14v&!=0X1*A&^qJr55-vPWCy`zjy7@>UL=%uGR?eyc@u+*0|*_i@3g0S+~X^OXJ0!J41isN@@LS%$xS'
        b'JKd}gQ`pN-8I@phPzqF+deLf_8q+}F%&1YeAc7xwpXO8j^)Ri=?t~QJJrCV8Gf*pRcM|fLg5NBpddX72zv5EVxVkhd;QQcd5'
        b'9r`uPg7}Nz@4^3jJQuuKx@tsD4t6IJ4ZYRr|IgZ+Ax{6^984?gVS|)fG`hWs{=Lxg(EAM5V*~fo7vP=T8dzYK2i};=TilwDI'
        b'5AXpLvh5d_NeiupNH@rVI0@dFIl5!%-M*~OC2}iMt`;o$z0olI%3rRu&l=1qxG{N6P)*RPd@CghQGrPk$J+fHx4`3YfC?WrY'
        b'u~N$jd?cX>}~>4Sgp)o`8Epaj`HD2Y9zM)&Hy+`fcrduFaF-`;%uOr(6r-=|5wZ4*`zgPmY{Rh$EQz(zFNok!u>dJb=6Z$sE'
        b'fY*jIYFajK$@buLq*CJfK`+5Ej5Yw7<F;#}@SpVR9&Z;@d7`KM%jl*9g}ED5nl;A*>MMZIA7ZplAA7hDb852JVXMnG@gA(%O'
        b'UJVjp=^XCEouH;OkJMt;<i59KGIjI=7ZmCAyBBrsMuQS96lw=n>LH~Z&=^SQ9JsL^oA@uucZ0Of*3i|)6I<Tq*@drOn2XZpJ'
        b'|F2&@TR#K6SxxPMK>F`2GYwh#J^o$b+Lc-0zutE~pcv=heeIneA*kELf?ZP_Qo!h2d&At{@1M5=Zil?#SDj`$YYo0Df1}A(!'
        b'T+IGm$NYHTTngKB8q$PG>xU!ogwdv+8`@u+;2&>?`?V^D=2rAdeAS*vgFxssPm_zF<%4hWZNoi)#1k(aLK!X&XajgKYSVDIO'
        b'OTx5kj8Fg=Ny!QGbY_Tbw=eOytt|ZiDxF^lGWz;3)W;AyLKzo*z40^v(=+VG`_I95@#eul(mHz%H(6^WrY7N2BjvqTdg1l@C'
        b'rX!+P<Pe4SkI>2yz0s1tBc>ou8)BG25dp`MxWQ+Hka!wJ02@3udnfIPIRnyr%bdFpsPlZQT(->a4zysY`coVoyfebfI{R0Mh'
        b'N+#kKF3h{%a?VTEtPlLB^rycs3xO0scC-RT#ms`CU`?>56YP*12rFQPpeazXbOFZ2daa!&a3m2fz_n$hLZNqwphx^I|_>Cx?'
        b'3DAQ5)T23**T9eAOO@}0EY5kGxBz%1n><;n(8pRw+D&Dw<!Vd|gdlr0IDcnB-dow|9)bGfS^SGvW9_wVY0@G{Tc^v{n!rQL4'
        b'I&2o$g|D7=g<Sh6?v{<9Em(HY(JV~fWGWG;r8$Y^1R)3TgeT6QnfpGP#~{=kr|ak|2GzIT-J>IY<;h(x?n%7L9>D#l6QAR8+'
        b'~s4^@%M$=+A@V3Ufp3pKN7{q5G$1i(Hk2-@zHd7ZjXp7RREHKH&E{6orQ2zR9zD^==>dJlf}F6b$_T0aj=YJp'
    )
    stream = iter(unpack('<771q', decompress(b85decode(table))))

    def read(*shape):
        if not shape:
            return next(stream)
        return [read(*shape[1:]) for _ in range(shape[0])]

    D = 10**15
    # Head 5, transfer half-width 3, central support n = 5 + 3*3 + 1.
    n = 15
    B = range(n+6)
    letters = range(4)
    r = read(5) + [D]*17
    check(min(r)>0, 'conductance')

    def family(skew):
        rows, tail = read(4,5,3), read(3)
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
    C, F = read(4,4,u,u), read(4,4,u,u)
    R, S = read(4,u,u), read(4,u,u)
    special = [(1,2,1),(2,1,1),(1,1,1),(2,2,1)]
    edges = [(a,b,0) for a,b in product(letters,repeat=2)] + special
    triples = [(k,l) for k in edges for l in edges if k[1]==l[0]]

    def birth(a,b):
        return 0 if a==3 else max(2*(b-a),int(a==b>0))

    def label(x,y):
        a,b = x.bit_count(),y.bit_count()
        return a,b,2*b-a*b+(x&y).bit_count()-birth(a,b)

    # A neighbor in an occupied color sends an arrow to each other color.
    # Group triples only if both current labels and all weighted moves agree.
    cases = set()
    for x,y,z in product(range(8),repeat=3):
        k,l = label(x,y),label(y,z)
        moves = {}
        for bit in (1,2,4):
            h = q if y&bit else p*((x&~bit).bit_count()+(z&~bit).bit_count())
            if h:
                v = y^bit
                edge = label(x,v),label(v,z)
                moves[edge] = moves.get(edge,0)+2*h
        cases.add((k,l,tuple(sorted(moves.items()))))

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
        if m:
            w = special.index(k)
            U0, V0 = R[w],S[w]
        else:
            U0, V0 = C[a][b],F[a][b]
        U = [row[:] for row in K[a]]
        V = [[2*q*Y[a][i][j] + q*a*(K[max(0,a-1)][i][j]-K[a][i][j])
              + 2*p*(birth(a,b)+m)*(K[min(3,a+1)][i][j]-K[a][i][j])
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
            result.update(zip(*pair[:n]))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Batch a lower bound for x^T y over the left columns x.
    # Put l_i=floor(x_i/R), t_i=floor(y_i/S). For x>=0,
    # x^T y/(RS) >= sum_i l_i*t_i + sum_i min(t_i,0).
    # Here sum l_i <= Q and |t_i| <= Q, so the absolute bound is
    # <= Q*(Q+n) < H. Adding H puts each digit in [0,2H), letting
    # us use ordinary integer arithmetic with radix 2H = 2^64.
    Q, H = 1<<28, 1<<63
    tested = direct = 0
    for a in letters:
        X = sorted(left[a])
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        ones = pack([1]*len(X))
        rows = [pack(v//R for v in row) for row in zip(*X)]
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
            for v in right[c]:
                y = [dot(row,v) for row in T]
                S = max(map(abs,y))//Q+1
                t = [z//S for z in y]
                digits = dot(rows,t)+(H+sum(min(z,0) for z in t))*ones
                # Unset top bits need direct checks with full integers.
                flags = (H*ones) & ~digits
                while flags:
                    idx = (flags.bit_length()-1)//64
                    check(dot(X[idx],y)>=0, 'pairing')
                    flags ^= H << (64*idx)
                    direct += 1
                tested += len(X)
    return dict(rate=Fraction(p,q), survival=survival, pairings=tested, direct=direct)


if __name__ == '__main__':
    print(verify_upper())
