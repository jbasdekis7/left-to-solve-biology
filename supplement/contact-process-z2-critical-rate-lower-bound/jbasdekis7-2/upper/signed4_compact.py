def verify_upper(p=5499, q=10000):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    The table is 961 signed little-endian 64-bit integers, with scale D.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C[5,5,4,4], F[5,5,4,4], in row-major order.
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
        b'c-rk)X<W@+*WRZ|q)8=dqJ+{wBT}L1G>{BMk*N}y%20_$nj}#o%|s|^rb$Fa8Sc<&Rw_*zm6FPNumAmiaK7C4^L~6kJm<^$?'
        b'X}lh*IH{||GoFwjqL6!-(5LK)Wr5gQp8E*>yIt|xqyqLrL3=IgmIE32TSbE__33J`W?-y@bhaT<kt<Wnfg|Q9M@XDd7Oig75'
        b'VE-!i8u=vYL^yl}-r#&E%6<*nhlOHe9=qMik<Uzn1e6qBv*f-*IA<F8ZICAjJCo!Y}8=2{{oF5ri~IMz`V&j*o=!-1q*<y99'
        b'O_PCF%q3E6&B|AXsiLYmJ9W>@YYq}taYV3LiHQxQpq)dDnf%~#AXY#kwUKK#lGr4f>JY@KYU6piT5ubUmoi?Q-(?+f7ChZep'
        b'X8z&^#aac!4f)JZsCDId|gghA)e12s$jYt*fKMUGM$e6ULSm6Rf_6G*kzU?Q3TkfQnBybnF?^^s3@ipSzCh}*}$fW@{cV2Bm'
        b'#zTwmMM8g^FE_6reOO_g(7yxq(s*~!jzgc#e`1l*C?OLf;sNU=3DIFBUw%a4jttNCKS?83_7#;@Tp(mQ8|O03MTFE0RP)^xq'
        b'miP7#CHbU2?=*Fe)<6UudS-MpvOTYJ-5`d=B*%PK)@zwFXGQgOsN+^J{sT4U$miKo-Lv=ZP2TI%6q{zNJv)`kGq95A-?5ZJJ'
        b'tYq!9;EUDI{iFoxqoqK}hZ)u6g{xRZP{rm19FAX5wp^Qr3iA(v4``58RfKfZA+M8i~EXL_vHhA!h<Bgb|KB-`{K)1l)BUmr`'
        b'e8{TQ1VbS}`xdXc`Fc`qTM=g%v)FC=8&X6cE0;7M(&{$;l=Ld=X_X)w`$Mcz%3i@E-hZsbG80-aZCSZ`0ha~qTi5f%~e2tXX'
        b'ZtuigUGzl3Aj}S>ke79_u=3MY0sGj$Bz7Ezq_-gtY^r8QwyYXD;mojb#bLtVI(l5#u1`1}_a=+_Eo`zq-zrI*Wh|smS(RYLh'
        b'G4j88_9s6fT<4wHE-WX+M=-c37t%w0Xl6ff?H_My7?3BVu4mVmx@8!f8;+JD&tcVrIlmBR_g51;|Jj7>m9pA)7`QLlLY|5M*'
        b'D>pdUOaH`mOq{K6}Xqv?XSz55OPGBJ4Fxcc*r(xR`q;Byj$$21#}5{Yw}vMSCx>BY{iB;Sg(|8L2QX@2@%_1>XL@OmG|zCYC'
        b'xR6Jj>UW(0e=*{`Qia5ccmjflk2fTi6pkhB!`V7Uzrt_vU&peahZQIVDp;oscQ*8S3(@2~lu=wM9`5d3b&L&;;HqNeRUGt|8'
        b'=I%a2Yo)Z2MGw$%oCYF5OH%oighx+m*YDdL~coM`GXAmo6fr%3(`LPmK_Vzr>Rm-`st3jdC{*pRGQ*eA}cI#CJSXsyPR-RNU'
        b'f*sRQ13RsVQHW`zOglwqp+k3`_kT;#(-|ia|Vqz+;^%J<u>7@PGUP5*@kA(1{p8+$s9d$$>xJ$R(*t-EZ-e+dCA+Fl9!H@y)'
        b'T=(<14^xYf7rRw1y1?G^m)EvCm{%@Xo*xN5F#Feq`J)dB$0hz=_y7L>`}_a=(`uNTB*$bj|7kv<r`*N{^9wrGR+{`vocHl1c'
        b'OFB2f880N!V+&s_MZC77{3@23jPb<&*Z@PH3ydY18jrF{?PBfk#_eD^g~T&8*cn&GF?{b{`SKBH=evb;~3k19LOw!WW+5S;e'
        b'%bi$}aOT+8_Ltl~albAw`dWjthW1ooeSM3cL7_NHO1EOy<iY_YybZyRNF@Tod#A5B`GWUq@2#o!<Mo^i)0Kb+Ucm^d9rB+85'
        b'2vQ2EizFQ!g0nNjXh<z~=(3_p06LG4T8n_tPW;7jK|5^Vt9sR8?$H=%Ffx>AT^jikH9Dc^%$PH9eo6%Xz;K_-LYEcll7<~&8'
        b'v)9hW{&f<KEabZZ0V*cQEZ+|NOYxmfNQW%#CU6{T<&18=J&~W7d{(;t9;cG1TZF|n0Gs1Y_MZ6LZWSP(UPhrq|dTMD~W8YLb'
        b'ccX6w&Kn`WQ>kxQ{N!YkTh`+IVhCncO+#kqJh1eJo^R*+$(xY-kAF(O40|@M;5+Q7V_sJ<`$FWAXLn=A7nb#Z_hZTd$1Q0}d'
        b'_kl9@=sUBN6`K=|2EeTi4Xt&Xa4aSrHMSm{P`!Ps#*VHcSE_*N*VcuN7=6b&B8CQk1ZA+R3F-m`Z&=yq4zEhk67Y7S<*5#8+'
        b'!Ty)uP`RpZBkksf2%n$Adir7@MWf`zs&g_2MVFRUr+N8CAF8zp`U~e>zKjx~mLgUt>P&X{L-f^t;A|45)il*v6NR2f(`|j*r'
        b'>7I5%_5K73PV!T&OF)!r26*Vg>K{t=K?Oxk@q;wTkL*_vWrqkm7-SJ(?`zf)<&c!RY<Rs-^l&Dm%^hwTskoU5&)DimLQY;u1'
        b'?)=JCsxj`RDZx)vUuZC<dB@E!a65cF0`JAOc&nIj;>agx#MD;h`1wWEF-5U)NSAm(QG=zDf`*OQ*T_oEk71BeXA94A4&;jx5'
        b'-R_oJvf!&m3ENS8wK_n5ycXY+fqXE#F(jw9w)=O~Wzvu|>&YD4GY;iO+-K?Aj<R#lCItzx&GMD+5XE}Dyi_v-=khw;_7nreX'
        b'KuLCC4q5T$cqp`^fB(7!Fnz9V<fprsevVqO^V<)3E1xl*}vit<nNBRn`d(TXZ{)8j2XTDFZ*9+<E;T|-zy#M<thCa{yCYp#G'
        b'FQ)oaYawp0e2O{%MfGk385PfAx8Uy!h=TqV}`&jsF(s+zQNJU`y||hu%j1_2;M1x30{)FphXK$#%`0=;QKR8#%l&ANX<q30d'
        b'q%Ryv<d_OZlCS@gLQZ6w^>Hzi{zyWZROh4BA<Gt!KKzNt><nHhk8w69VMJ6P@|+V4YUBXD2w%vO|4ha5<{dAbzyNvWIkj=}%'
        b'<&$#c;kl)8f?QdF$Be^83@)-OMZ|HPSV8O4hKKm&I>yb$JxaR<Whec02M=(EpPo(EQ#@pLHw{?SOC$h{JBys-nQ`4CY6o&re'
        b'Zb^$zD4=ge5^+Wzdvj$|>VeOzd@;Zt_OVVm%qr+pesRA0LZkSgtT2zIjum=3rF7t>W+`N!h5h;fb+eU_g%vNvpJIRA`H=H)9'
        b'R4R|S)Uf=;r`=i$Y7|;1NXpz#`lxppD$mHdLa0^s-v#;E#j#NuHs67z1((@&}qc+q2G_q1-`k4dyWW89hV(atth@dQaQkG4t'
        b'-nIWS9i!f99WVnbbj<f7vH}R_8Roq4w!S?&2r^!aqjuAf4KO&hNL|Sj=K~YV)f%2KcV6?^$&=Vc%wd)pUD33m#*3>*Fry0|L'
        b'%4>yiH%wTXHL`Z`oOp8Xl|_&dBj{9reif9uNU(2rPr546R3+NJB>MPvECj;2l0zCupR)wZX@?rLARur%`6A>-ttC<5NN)+q6'
        b'!pJuKJerH+oUL9zDi?SCO8(k=ezVmDw|JH)ODI^KqqV|~*x~al*$WT>zeTu(!FEk@$kgsKZMO!M%`U}109r*z}&1Hl2)U(2-'
        b'@n^*Xkhk=djZV+S`Bi^Tz!Ux&T<iy9Sp2qKySnZ<^qEe+FFV06U&Sj?!Qe@Wv)Nof<m+Hwd43di`i9d+iosJ0?rxnD`1=<gT'
        b'DXd({<(77nH{jtK03PJ6ZsFBTsN|#c%blWSqJ_{Wjs5$jt-odbc^`D87%)hqtcB#QTM^*;kXJMI8ruItyRF6KR3dr2>$`WA-'
        b'0#u>$qHaa5L~{RJ|Rd>fqAay6XrFzxZwhr}rYC!&b}8qoAKPSGCQL^Z$MiEJ>adJ^G!=G<ss#Xo-#INX+JgmsogoIoETgGU~'
        b'1yNSAR#|BJ)Bc%py(nLmCh_aXH^{mC!;IjgY_N3G{{QS05Yd^qJic;uny`jtADvI@!+tyuQkQ`6t%{z5$!!#>mM6HI1Aw7)C'
        b'YPbSmv{*!`TuwSe}+TNlr*%Vd70^rf3yaF-JH1>X9Or7VsBZ<D$z0Cb&_|+T8FUv)MCICN^6PX3VuoI0*<tiIxGP_sNtk>cD'
        b'Rm!zD?wI<6FL7isR}uWqHhN#%gub`!po?V!=l%C)6Dh=r<QQ|6#n^i6X$2?h9-WZPzlVIMDnAt+fuHW#szOD?3lsBMNZkisG'
        b'h^zWAm6qVvAi7^zmM@g#esdLMB;>30{+*U-to~2W$D|qt;$zw#nD$k`ey;~L`m{`HXZ!X<~8jaL42E_=~Qi;+wb_B!#c5^k2'
        b'+2o3#0CR^70y17{7jWgs8&K+2?e`I^dQ>UQ~<1_>MuHNid|)ypk1);MeumR)JLTE9-RCJbo5l$S`M{=m_EaSbX?!BkGqt|8`'
        b'0P_>mLmJ-lEi?96dn6McIn<Q^oAvC;S653Zu$hvc{?Y%rER*DKTq+z!TBYfg+m+}#npmHPkO$!4GjDSzyLaWqy`ZqGzqQE~t'
        b'0X^`Iw7xC^vKR+r+R(u2B_;!_+ey8|1BaN>J{V~&beX^B$hgvt&V*m?&%kQR1FZ8S8)?TlG-}S`9`Vr{+$|Xt>J?IBx>P*yE'
        b'$i0vGJv%0u%)r4t89b=}l*@!2^^SJ1WbO7()V;zudP^7Zi_h-(bq;Y_b=0fbz>n-Hwl*=`lO!bOzg>ZR3g&3f=Y(IMXOMa&{'
        b'BoWNUVVT(8b;_rci?ZSJxOZO2bzajxB~LrnqJ2i5Bv3&JVQNHf2N)2O~|LDT1RUs_;Q%0&>W5L*vdjo_8@Rng6(9V0pEC9ZT'
        b'CIcEq8C1w!k{ncbt-}MP2OylOKe@-wpJiZw3*Mr~c?eMfiPSQ!zb3^|zlPvjKUDKXh{44ctxd|2ljU^{#6wxiS;=&-IKoq@K'
        b'G@y17*N^fQ?%UHOUv@H0@=4YY<-wD_GI2Aq&G-lZPEO}$grs|bF&-Q6=TO`U%=Ye%LKx9g(3)_dxI(>bv_O5lOZyvtb@kR^L'
        b'Ia_|CQq9w_71MsYLeFt{~uWrP7=~DRRMDREtLq2-ZGlk=^Zo$ss{nUN+9T)9A7v^o>^VuJwF6uScL|btFP7BEfYJi`WM~vqh'
        b'f`|IE%I+TnZoo))vo7#@?#RC=hTca$Ve}!S)b+&2KA88nSl;i4I@CS(FsXaWi(gezT+nAO*}R~IdPlR_xfHZwt~%G2OoP1O<'
        b'&al|eMU=WT4q1S(QcK7vyo4g=y1v@<U7{&LnH?4?|gGB<1XfJ$<xBip;vFxySk0q_w<*JJwrX|Q4x!&eXvFFrq5c`Wp{YVH*'
        b'45w+W7Y=K-$Jk7E|Z8_+9yCb;LQlOu9T7eX?zMb)CwGN4Ho=3H4_WrWFnVk0ZJ@nOaw+*TG}{KbXwVe*42F;qQ?cdhG)E<F$'
        b'Q=F%y1E7nI#Qia2NUHk-^w-OI#1YPFDmi0uOj(3oj{?V?0B^7-^8`Q1ju|ERUN{ZlvYk%i8Zc0)|2<k!g?rs#`7SGVI7^5^b'
        b'$9@0TVGO4oNmf&}>+ho-m>OAF)6L^exGh)<FIiud3aW?5V#Cuh_aU1ncyL`}Lqa$#gRM@^Up^qMxc)l9;B?hS{TQI(_UqZE&'
        b'JY31_sQ$)es$KdK`w94uEq{e7q0VvVOJ3!`Ki(2K*aAaG^H`pFkQ{m;B~(96gVelY5btT)!U1{oldUG%j=FAUw8uQ9*1KqWH'
        b'jR!t7*%)W3xOA^p0I|x|KybW=Th$t_uJnjuR@=MEbLx2_Ar^T>)0dbqpt(rzoXO;?@i;9Vd{V2myX%uGpPSpY-?}nARlX?17'
        b'nZyo$}~g8pXlR(|h<>BJyo2+s-(F{C-?iyC8rM>tV@~Zff5ft+~F1dhfhvX;Es0{JI^c0u+&G&%R3`HORACna!mS@!K<YxB6'
        b'q9Nm>c*BJzr|E8!)u%jwlB=!f6bIQt+2cD=UO)2Q{m>|JKC3S;d6a(DoFN2XgIwFN%o4xdjB@cyciinW5>%2&^y&&PQ9SzHw'
        b'LF45CaUOtVy&T{|WRDigzf80JXILu^@`wQN51n)mMd~SV*{%HQbVJQGv8!Xh`hrFDEPJNib`XAZjwZ;Xwc_ujw1N6g5RU^L!'
        b'>+hET;*b#hqk|F(QxHF^?5#~Iwa<8$s8PHad|96L8F<l}9J16q4!_5dh*`+X(bG^|9Qf@U^2OdGUWnr@8&}{+Eih_Y5BuJC9'
        b'm*7c)KXd!sCT25myZkfV&3VKM4}<=Wn)Wf?MLu^iwcSu!(Ok+!*vn#<NMe~9#K4yTO@3cJS;{_rRtzR<o#hAH{x^@&C-cM-i'
        b'i`_V`9j6t4H|WP{c7m9I?m_{VXnvJh~kHOrdprngcuEy_${&(BBSH%F>11u8|WQ2QYt@)|DZRy6LK4v}usCPND|Xc~SAcbYe'
        b'YlxbGM~SO(nu%!=cje}9k8K2eAl)w)3YIdxC=s`<8?dQWO!tjR=O;}c~W1+Whsx_NyL{EKZELp1EqopY9EWcD$cjYF37=fH8'
        b'exk1Sk^AkyO)n72aSH>=$JcfG_e{$Rw;P2;D-q(ouGeYPBRQ&Ne-r+=QpH-T-kh+&;Z_+BiLA`r*A9gkQf_s%lx~|h8lWF54'
        b'v}H5uJl$@=#*g@Kmo9qn0QzC^8_P40mznbJ5hv84Ulzu$4?c0yFN|GBA4>P;X&9l8J*n}IzK|`XW8et<w+LD}QSTI|N9xW*V'
        b'tlb}!T2kTmziJBDZ$vqA^w{x@}0;WSmXz3E4?a-`u`wN`mV4S@dHAx&ZKyEAx=7z`VQ%vY)z^m<BTtP@&Wg+jN&3)#F4U3k`'
        b'<xe-TZ>`Y$!h^jx}+}x4GxyHad6~X6YF1NWE7sa>y%1{vsRuL{}hAw-(3GIq2ImwYoS@)IHPHP9_Nbyc(EumkV)S1-8xRfxW'
        b'D!{qPv#?Gy`H(~R$ZZBIb$4UFR!YljBF-r0Y3xj5pjzwMrW9Qmi*?lanrc~cwB_y+3x=F5x^MZC-BA_6y3?;*n56OK~nTTgM'
        b'p9qJu(SR}0id3P^NKCJ*hxA4!p)O*(4^tYSMq4%>`dQ}lTE*T4m6@<P@@|E>I$h5|(glo|M;Ebp?gIuk$BI-5j(O-G(Njmbd'
        b'jcQ*(txu6Gk4FRI4ynBUO7ULwjY<v018al0R2TF;&96>$3H$>@e{lvv^3)ZCWKezPT4`E<@vOohY*(layEXZ{Bm5Z3sXwXzi'
        b'^o!TmQwGhxdE>~+ar#qtl-^Fd>`zsnoVNxOH6vo@PXU?Yh5MFFkTk&a99Ddc9q_~diebhG6)lg'
    )
    stream = iter(unpack('<961q', decompress(b85decode(table))))

    def read(*shape):
        if not shape:
            return next(stream)
        return [read(*shape[1:]) for _ in range(shape[0])]

    D = 10**15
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
    C, F = read(5,5,4,4), read(5,5,4,4)

    def birth(a,b):
        return 0 if a==4 else max(2*(b-a), int(a==b>0))

    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))

    def mul(A,B):
        cols = list(zip(*B))
        return [[dot(row,col) for col in cols] for row in A]

    # J and P are scaled by D and D^2, G by 2qD.
    L = [[r[i]+r[i+1] if i==j else -r[max(i,j)] if abs(i-j)==1 else 0
          for j in B] for i in B]
    J, P, A, G = {}, {}, {}, {}
    for a,b in product(letters, repeat=2):
        U = [row[:] for row in K[a]]
        V = [[2*q*Y[a][i][j] + q*a*(K[max(0,a-1)][i][j]-K[a][i][j])
              + 2*p*birth(a,b)*(K[min(4,a+1)][i][j]-K[a][i][j])
              for j in B] for i in B]
        for i,j in product(range(4), repeat=2):
            x = C[a][b][i][j]
            check(x==0 or ((a or b) and abs(i-j)<=2), 'C corner')
            check(F[a][b][i][j]==0 or abs(i-j)<=3, 'F corner')
            U[i][j] += x
            V[i][j] += 2*q*F[a][b][i][j]
        J[a,b], G[a,b] = U,V
        # P L = L A^T, so the reversed prefix must use A.
        for out, matrix in ((P,U),(A,list(zip(*U)))):
            Z = mul(L,matrix)
            out[a,b] = [[D*D*(i==j)-Z[i][j] for j in B] for i in B]

    check(not any(G[0,0][0]) and not any(row[0] for row in G[0,0]), 'vacuum')
    survival = 1-Fraction(sum(row[0] for row in mul(P[0,1],P[1,0])), D**4)
    check(survival>0, 'singleton')

    # The first n rows of a two-factor product need only the first
    # n+3 intermediate coordinates and the first n+6 input coordinates.
    W, left, right = {}, {a:set() for a in letters}, {a:set() for a in letters}
    for a,b,c in product(letters, repeat=3):
        # Individual factors may be signed. Products in both orientations
        # must be nonnegative. Column 12 is already in the common tail.
        for result, front, back in ((right[a],P[a,b],P[b,c]),(left[c],A[b,c],A[a,b])):
            pair = mul(front,back)
            check(all(min(row[:13])>=0 for row in pair), 'product')
            result.update(zip(*pair[:n]))
        Z = mul(J[a,b][:n],P[b,c])
        W[a,b,c] = [[Z[i][j]+D*D*J[b,c][i][j] for j in range(n)] for i in range(n)]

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
        for b,c in product(letters, repeat=2):
            add = mul(G[a,b][:n],P[b,c])
            sub = mul(list(zip(*A[a,b]))[:n],G[b,c])
            # T = E + G_ab P_bc - transpose(A_ab) G_bc, scaled by 2qD^3.
            T = []
            for i in range(n):
                row = []
                for j in range(n):
                    z = W[a,b,c][i][j]
                    t = add[i][j]-sub[i][j]
                    if b:
                        t += 2*q*b*(W[a,b-1,c][i][j]-z)
                    if b<4:
                        t += 2*p*(birth(b,a)+birth(b,c))*(W[a,b+1,c][i][j]-z)
                    row.append(t)
                T.append(row)
            for v in right[c]:
                y = [dot(row,v) for row in T]
                S = max(map(abs,y))//Q+1
                t = [z//S for z in y]
                digits = dot(rows,t)+(H+sum(min(z,0) for z in t))*ones
                # Unset top bits need direct checks with full integers.
                flags = (H*ones) & ~digits
                while flags:
                    k = (flags.bit_length()-1)//64
                    check(dot(X[k],y)>=0, 'pairing')
                    flags ^= H << (64*k)
                    direct += 1
                tested += len(X)
    return dict(rate=Fraction(p,q), survival=survival, pairings=tested, direct=direct)


if __name__ == '__main__':
    print(verify_upper())
