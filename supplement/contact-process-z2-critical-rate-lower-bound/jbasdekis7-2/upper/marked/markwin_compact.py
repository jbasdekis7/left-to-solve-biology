def verify_upper(p=8, q=15):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    The table is 1047 signed little-endian 64-bit integers, with scale D.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[5,5,u,u], R,S[2,u,u], gain[22], in row-major order.
    R,S replace C,F for marked edges (1,2,1), (2,1,1).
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
        b'c-rk*SzL}^yIu`SA<bzP5v36glu}7VNu!jZNlB$hMJZ`eBr+8GC!%Peq=_aC8Z>Gm3el*NG^ps^*YoWI?>?}<?{FXN_hkLnT'
        b'K9cl*FCIzJ<s!UtlsF}8_G;L=BbW86lWplKKgiBew#-)53+2xKRl1Tp3*<1uE#|F_RE-54;rl}WV;B_kh3I2xlt#FZ$2Rdan'
        b'&?`J_b@VSt0sl8zF4_Z>Mj8nHSU3BfcUG<iVE%6(3m%F+U;LLfN^LU{_i_LC9n7n+bhlgc$Mea15G9$bID(jy08ptkCb!PM0'
        b'Ahy6NXD!c7SOlJ^Q??Sv#Q+PQ6!IU%)ERen{le@*p#U<eNb37MMaFVG>Rs4?s^BQqhnxd|KJaxxIXRc~gz*a<n1^2T5taJ`='
        b'2qUDVfBJ*RV>2KiHp66ro1@2>I<$H1p48)~4$xU-VA=hu88_f|V<n)1py{V&wm?cEAlHG)SIpg%ohLMnt?y-WS^BKtD#dmlQ'
        b'su7Y>q`b!qcBE@842#$qh-Bai$(L+|xU{Spz6)IO9s8Hu`9Vldj*sbCaYEYOi74)d{FC0-$#O0X#N12klVcPiE3>%|FfAv<z'
        b'AP}^Pl$ooZ(X-?voRsJ5~5Px!{12bGb`+72(ex>Ec8T{kW;O<V@9xEAvga=D2<SJw@rTNEg)pG!mO<Z10lPVnCDl4KlkziGy'
        b'kRVH{os}6L1Bt%`90Oz(6|HU8f{-2x({4Ht$$L$kec{#`XOS#5y(7FB$$`l(`oLcgbAeL}b?_A@Vu~=9W@~xGQ;Dm0>;Q5&u'
        b'cfUxa+n9eRHdb~)6?<Wrz<uPV#^!8bw{@Fm~+B0)&(k^L+vJHmFaYqGA7kbXUm#}SBwklHu-xOsmqH{#*1b?lQeAv_Gb@_8i'
        b'*Va@kant+|rE5=9OYrvk%n6&p2Lbk1vjhF>)r&prDh$bOo<_jb2koPNA`4usUL-FOOm8y`R&o%#XFY=O6W+8eJar;NAh&@|{'
        b'kY>hyu5uniT0)0@)$<dw>0M1?o*e2juGU&^6(LaqxpHZc_YoI3T%k(HkAbjsBN6BwW)(gS`!o;vj40TzSghw;0Q<Do;|mG+9'
        b'1hy=6^eDk1>s}GSRV-Ek)d!M-UVNG)k9t~>a#f36B5XILxdgm=CONpW4k^fi=@k#y`>3J{WS7O5B_#Hr<l8HA>Te{s;_|`kA'
        b';+DIPA0hz8_l*f4y8qj;+Kw+^V|Qpc{OK6?k$ufcw!?Ku82};9c-mI2gFbmz@r=tR-aKVAaHH_;Hi7jKvXoI6}Vj)LKBl!v6'
        b'ki#9O6R{J0wA7gQQWHt7<=<xzA)2JxwKQr0y9ZsF`m+E#5srr-3AO0!_ybHUna;Lf{R!d0pcJCz3Up1|!Xj5+TMJ5qtM9PgG'
        b'9GP97jF%5Map!29>1J3tUZ`Uw`J?hHh^cFktW#1H%9{~BfiYB=qCWL6)rf@YcBBVii=?5X;_De8ay|JB;H<c=Kw=k~_n>vyS'
        b'+|IG|c|IEmX}q_6lPT(d=E}QPJJ``)*pcY~K8nLz&lDp5En&V|7ysVg{{Q#?zyA}zUq9-_^rmUFzwIjzxedEuoP3%sJ3RGwx'
        b'%<}-N$KN!eBJk5RB`T)+`Ct-KKwKqjrr%qb2W_bHl0=zr8^g^FKXysnx)Z1g%m1Wp?7xd`K@oTBlc00!yo%uJp#GPkZ-&5Wl'
        b'`Br8toB(X0s9I>jebbLh0~%)q_U_v2G$ZU~CMW%fg)#aTwK2N_+gi(`alLN;iIn-GRzuo=uE@^tuna#wbAU0Qb*3FMrW!c}w'
        b'?4{e+$Kla*JuL;i}aYk(cr_0wOa#{oaLEU0h?`edK(58FV7KXy{ab34DnZmYS&k3ozg=WHrNVApcJmHaUD%X6H2B+)Ojw@9D'
        b'&q0_U@%t^h5^*ga+Tz7Fl8M-Yv&J6tFa&AK5U%IL~-3`26k6AY><mv0vQVn6u^JK0Usnhvkc%o0D0(#+DyA%ANcRSSGvlH>W'
        b'W~yPDzK{^+^PVXm@O;y&S+${z_9s6VH`j*?qpwa`Rtf}i;2!aDsoM_wk2bex&cV*_XrETz-!xjuW%W7><jJsDyp8I2md)8ad'
        b'+GcrSRBUgKs}dyD-kIIu5$Xv&&CY@zW&6bhrb%l{JpL?-+KuA0^jPO+0h4+f0qkc78BA0zp9?B+8;+(f5G$n3Yx(?_|=6C=f'
        b'P)0!r-?Z9WQ}<&th^BS2^DB+UuCJ`FF57Ag*gqHl90y`GkdJ?gaSlcMB4C#r#I(g;Vapam&h->7~Qpd4Knkorp`Sjr4{=%p>'
        b'z=blouWFim;hfW1$LZp>9v&wsNMp6lrH7AW`AatiakvNnO1$iqKLBkRs0{`Y#egpFXIiD%h@6Tr9MC7mb<zXFdB_pw1PnmMD'
        b'7lg`eD^=HO(u+I3tC^P|cj;~VEP8hxWYCD&MmsNt`_(R-FPix!)^62#T%4V*p<i&Hs{m#opxJOq`%3imH9rXsUw7ZB?+i{ys'
        b'){r|}p4Zb2{L|Ndq&<ZlVSPS^9=daE&{;pXAM?kPf}Qr@FJ<n-{}Sth?t3RRxlqT2(-%81-v7cbW=n_fZWB8xj{AP_(c;`*K'
        b'0>zWB~G5f^MzG5w}>I^>Ak(gn*;fRo^`RtSU)=BltuYD73AS7$^6HTFRk=vGvpH#jDx>JerA;h)7t;w{;fCNUFiJ3)L$lF(h'
        b'G5%-{NJ_MO;7rF6aNfEM^9ET6f{OeK6hm%0DZ-q6~Z@Vo69O_<UZyJCdEQ{@#VQcjaQ=bo!(EBKW0Tu;YXX=3X9o(($m<a?|'
        b'u_Fy#0=&+NN|xzluwS|a-Jfw65<>*)MHz0V@13U<>z{1l<;ZCkIiI@Jd|le0RxF*h#Rsh|Y=u?OWc&(b{yFR<vk?1}xF@~9$'
        b'x<h82q)LlmOqwy6Q+{ck`*BnC)Q=AXwMJgscAUA(fCs+_TIb|v1S#<c%TK{pXf?c1R`y0F9XQO&)Mls|XgnI<%LvPpTo+^9v'
        b'Ay4j4%BNZX=*iAl1hk+oW>v-)tXK^EhNnE&Fi(F`&5#NFBauw$iHN_tRJ#)O{$%1J@-__o<ZcbBJJR`)<u4f1i+Q-jP~8;li'
        b'#;p3{}uSNWe)yQuoo~OA>4=OJK06F#!GB}^n%1h`!AvHvKMC7HwuHF_F~yWPD1whX5aY@{j-wd=T4#SMBBYSnWIj}Kc2J6!T'
        b'e;Ns?Sn7{M}zq3dtbetgP2aH~j49%xG?$_wVaZ=;r-xCUbwUtHQ+tN>7k)k878-7LEU1?vQ+;CCt#K8{Z9Z(B0GC4oue5;KL'
        b'DJ9~21zc1154M!NI&t02^9E9Mpx_iXv8`-78(7$L8x!e0j2Q}^SmMcs_hV_KOdF9!RiUJ2FV=)<g^`wJ52&ey8yv!ykNSG}O'
        b'G$vMb*eb_Qd;f>XJXRSf}RhJbtP_O%J0aCnc>Ecq%66hz2{N8?4<;01+w&`U?*JGURtZ1a_zA-pOR~`F;ik(SG&?|i6!tey='
        b'Y~jLZ!n$<z$MbCK;%C_Z-1jQX1Gra~pX)pfJmvNcy9x5vughJNiM*Rsy!IcS|3}ZhUQJ2?a-|Al9MQm)G&?gaBZ&74$zN^D;'
        b'Lj4*@#qBf2Zs<psb#1iorLL2&v1@(T2nqv(BXU3MRkQ@U2ts6ErR-!o*oHl!2X5qbh8zB-&*787@>*vSZ?OWmln~*-`V<5Gy'
        b'3m?!C<pwjOPx0-EJs^_m0&s-HgF&FLQrx0(b=tD~61NcU_)>{7?9?oUQQWdzL?TG?T+0j3bY>SA5!PaF1)=V>#;0_Mblob~W'
        b'7L*BYSF){Jt5o*kjlKGq0Y@zV9FouAeGXn6jSi2KmIZwz@=HNLu%u5V_I^GC*FZ2g+UB#V6Qi)<SThQ2eGhXM=gA^pZc4Rt='
        b'Y8T|A!rmLH!-^W+UBVXg^#_k?QUG=@PJ<<WaC|9F83##ALE@kY2Kf{8C{l75R+-}Z01bN%dU&Y!`2lhjSEHk*@{m4)_Kl~jR'
        b'+uME(^TPK9TFt=w^6({NHu&<~tm!|5Iuz<C4{fEZf5v!4_LboC`bv~r6L9=o`hG}YKICKJy9@c-ea)aE2X%FgbKFq}@h>9Qr'
        b'<Or3VQqd&I@UX1?9omHp4VH^qQkg9A4dC;)5uHBH-@doSU+)PDqaci(a&cde;{JW_vYuJA$0cx@2$6Y_F(<6c_?H4aza?^xY'
        b'?iJIjvrGVyFQ1;^Db;HVt@QJxy;kPzU0S;w{fmKU|5$Hn-sK6u+R(F7#*1jipCYAg_2_d)->}(PQ?~`drA*4?m-;lc=k^OCx'
        b'rsqQA9%eEfcvuHR%03I!Pf|CC2rs0QjzYCyCpANVfcy-O^B^VIUyWmE7E$cRgfLSNL6^$e7NpCt!x&D#r{p7T3(bYM^WQhZ_'
        b'<`b-_!Z*mfG3dv|H(MFv8jyY8P>mH5MUP*nQnpS!IOAx#lZdex4HbJ8`v;XjOK_0~pf6af2`l>HzsP{!3l!r%FZKA$w=oq<+'
        b'!;g;PyAO(S|E@N(-l7WmxD>BN=2%~zUTcv9KI?Mcs<ohQj$SXj=8XDF&Az%)6L`P(d7K<Zyw8kYzPSr|RaosmwH0I0Cbsw);'
        b'6HSBxnF~NXDe;|RQ<2`)<?gF!hF5%(>GvmGA=U50P@+zr&yQ4Pl4K7-l~YRyY@b-e(>;kRHYmVIm;l{G#mJ3pY7Z95IlFS^t'
        b'&Vo{?^;O*oI(tr>jQf9O79PcW_TD<O9pHi5>8hUj)$JU|-!<-}EWsUoIi#5rFlWHP23e1pm~lgAFf%vrbyn{R8Z+Y95IX#i+'
        b'RUeD^lg=lj@^B}3S^sF=R1hB){>^g41IapaJ<6x{;8-pk{+41A%{M7sIT6d^9X-upg8LSKAeljaBD%$}M{JqTXI(MEOmkZ0A'
        b'USH#`mNB*niGeYoN(R|oZ3HA$e$Bucz@2ldu#}v^|KcA~QX^nZ;eU<(VxNmqzr+c%h_rw7I^mg!?^ITAWocbOXm-_A*_<U~='
        b'xY-Ckp$dbZX5dklufeN^`>gC~kXDHZA^SCSQ_N7GhS@@IccK3-WLhv|1YV9CWU~8lKWE%^UYCS*v40HLpTy|xveCZ*^>*m;Y'
        b'*G>I3tLAtS%Qy7P=voK>QAjn>CIK(oLGJJ;SJ>9=GAT9VDOZ+yg+zSH#*NOnh5rH7z(jd-$(mjKl1(n{xN<^U2Zr}QDOC-iO'
        b'?I&H1+t7{eaP2HZ}0)>=|EGgnhHwiz^Foz8@CePvgRQU$VOJx(xh2VRg=77<TxL2ZNHKulMVTrYrdT)5$-74t>bPa*nYG>oY'
        b'eLHJG9Au_xltC&a1Zf&D}&@^T_qNTcK%jg~fJP~?F1iPZ^pT!^>L_L;Khm~Z6Zn$w2Atk%a2nc&CLj>>_f;P<{|fpr7y=~jH'
        b'UW1_yNRY^ViiM-|BaId|O`tD$u+GYm5R3(x358;QG+<`U`=(nik9+bd&t4f)<@CM^mgZhXG=rLUgFQ0+j$!woHn9|g)m*1B}'
        b'yiNwZneN4SHg_S%E#P!Jw_S~dzm_*e(@s#|1EX6q&Ebbub!y~y*!NwSaaX0EMq8invH1+*=AuTvmB3)l#i4I5n0s}Hj~#%1*'
        b'`@HXD8zBi+~5&i;7M}zn(4xy%;4tL&k@(7T}K}FAdXW8jX`tZmC-Z&bq?po;(KN`Km2ld{`z<Z^rW}Q|Jnn7$HMiU3XyNUQJ'
        b'*zagE&uP$@yidw>+(N)Mr0Z|0LO_9sb^=<+U4ukIVPpKOcjS&aBQ^>iIIkt|KBCIMU0nZ~lZjj0nFGb{^}op9>yP&y$s1dnG'
        b'c^ms?DdVtU|joQ<20H*hn~FI*`CzD{G=>=%F^pG<S;qu$T<T<H%1&f)bD$}FhUrJKU@>JTp_Yt0Wku`Z>!wVQfh+t%)Fun_j'
        b'vaHNV#!JkVfx}0949_HHbeB=Z1V>Aw;h`8j{zH9G;-!I)PNhaj^^c6fMaBeqmU_8E^`hGtzxke8BJ$26Rp!!MeOa)IM^uz;M'
        b'wlM(DaV%5I1bTV?ZG$r4!OU&Db0PAz$k18Q75g0}dNDj$U(Wh<Kpb}Vj^2J_3;%rh##)xbzlgNXuvXaJkSh6sszd*NR!tG)k'
        b'FRa`*hcF8!_Cgi9rB&g9^al*bt?a`E(vpMr)K?X@F-?qS5!%T$B|#XNfvYNk%_yvke}&vxmbd@ZJCKPm;rwNp4Y?}{>$WDNY'
        b'y~TE=zWmTT%XJ$H(4*|GG-fNmM`263gPV0?);xPU;rmXSMufbtm?#7?VcQFh8jO)|U-@ZDs%IU4{OfWIM$fiFJQj<G^yPCvK'
        b'Bm)ef8}mX=gj)XN1cyIkr$cw9rBRTKP=+X=pjMtw-QZi*;@{)$=7-LA+_#}U6RN5SXui}8bA;P>cbQR^(^SBN&UJb*mkZU2c'
        b'_*fHE0u!4%mm+?g5(^x<B``uw~@NLoiJ$C|rcV`-FZym)w{$ANG7NfZAy+x9!lSM`+OQhkS{($?HBZ!Od$K$mv*jI0QC{cho'
        b'GZ9Jq-SA_hov%SE_N_)E5;nn)XSPQan<l6}=NHKS5q&=QMuXIM8coi7e$zeVSGXX37}o;LT%<Sj7}j4D)_$(WJf=<8c^z;wG'
        b'QVBehI%UIZV)kr-St1lj0yb8SUVT<7<l4*(n%Ar&wgd|l>;o)|2Lfuhfu%A*=8D4a87=CJ9j?@j#glrk~ZQZ5$4}~7vt}onC'
        b'm-WM<BoX<{jWYYE@X$OWpf5<?KoDr>>@GUK{-F)v2w#fN`JJtLJ=>bJ!@<9*%m@bBOb~2K@n3*H5X4qxi*}j8vcFRTB`N0xy'
        b'wWQPoqB`>w2Hf1dhoVaVP(iT-E(So!8g#N|UOr%oy4g9R&<d4ZSgY*1i;zD#owce)9FnoI9B+y;LcCfSEVu<xi<TkD8@31(5'
        b'J3e0zGYGiK$&SfrhCLZMd%!)zNDU2rZDZ%2vOEdn*aT)s5i?I0A9X~0aBJ9+6t9=2^qv41n^Swc34%nN$GQm|%_37`&M9%;|'
        b'#Oqa%0POGdT2Ff5-$ti0e|d~0?#FVEVt+l0sgE4^4%ieQNuuZ;-@rNv+_#ldU9!|UbySUu!MrLl<3%%Y)Tevnr>Q#fh%XKS5'
        b'1Bx@A{y%LOT~s+3+yv|xOsx=!<K0sAI+)vWCxqClgPJIwIxdy>d~+Ab3zI7>rnBiJQ(*&OyYEm3iS2<$?Z7>UdC4wPalMxC1'
        b'y9u8^G)0jy45-=+QQcahm~mW{I!Be#HCyhEiLqp9Sl1cDSKm#<&XaZl`<xm9M(&ehtqp#`8no<N@cdMYB-=<i*rERZX!UmA_'
        b'nnC3x1Wa5V(MKUG!cbs31i%57!y9J=?HW4#?y@u<VNm<+QPoU^$Mr9d0-t$lVxiTa-O#)@0j6m`u|_}k0i_aFSWl$=ZL*cV@'
        b'L+tCW6-3$|JE^x|!g=CZ=F3IPrO_ZtUf6*3^FYx<oD4P-W|I-DAl8Q}q??=Lg^Tf>|=lX8<#e2{n>Mzv|1OAH@on6d$PN`s;'
        b'Gz`M%SSdf<gHgnZ-@+B~-RBoA{1bT}`uyPcZ^S{PWAE%6#AgL($NRUa55bYX+%V*iHu>vSI&h{;gmwkOkD)_LA3Ov;ckHHAQ'
        b'RquMn2*#`eQ>e!_1)BWOIx2I5#a0Q9x#0mIj$XEVlODW&+gP!L*G*@UF$aVaukc>hp@l(Zk%%;){73Q@~TkZWln|+QuRDp)1'
        b'V>@Ua?6R3b#V8>*^In>iHln*+Jnj;?aIu`@nqI^)7p?Vhg{+!yH?v?}BEZZO+YL-@T=RXI~@}3GE7IH^5kE{AINT^&w30Wtb'
        b'60n!<mN*F8nu_tC9e)<qlcqMPq~p)ijcwL6lI3rI1MPOlv~1Me7#;`v$QFe@gqSTfne3;PXYGOBhMy$>k|Zo{~_>`<i|#<Qb'
        b'`>vS;=3y2CDV_aF|`akT4sXhAF{J#K5Z%4K'
    )
    stream = iter(unpack('<1047q', decompress(b85decode(table))))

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
    u = 4
    C, F = read(5,5,u,u), read(5,5,u,u)
    R, S = read(2,u,u), read(2,u,u)
    edges = [(a,b,0) for a,b in product(letters,repeat=2)] + [(1,2,1),(2,1,1)]
    triples = [(k,l) for k in edges for l in edges if k[1]==l[0]]
    gain = {(k,l):read() for k,l in triples if k[2] or l[2]}
    check(all(0<=v<=D for v in gain.values()), 'thinning')
    check(next(stream,None) is None, 'table length')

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
    for k in edges:
        a,b,m = k
        U0, V0 = (R[a-1],S[a-1]) if m else (C[a][b],F[a][b])
        U = [row[:] for row in K[a]]
        V = [[2*q*Y[a][i][j] + q*a*(K[max(0,a-1)][i][j]-K[a][i][j])
              + 2*p*birth(a,b)*(K[min(4,a+1)][i][j]-K[a][i][j])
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
    # Subdiagonals of the lower triangular basis inverse are -N/1000.
    N = [[[0, 278, 721], [471, 5, 701], [1358, 106, 660], [2687, 351, 363], [321, 1200, 217]], [[0, 3, 212], [0, 18, 229], [0, 48, 212], [0, 87, 229], [0, 71, 276]]]
    check(len(N)==2 and all(len(side)==5 for side in N), 'basis letters')
    for side in N:
        check(side[0][0]==0 and all(len(k)==3 and min(k)>=0 for k in side), 'basis')
        check(all(type(t) is int for row in side for t in row), 'basis integers')

    def rays(weights):
        out = [[10**9*(i==j) for j in B] for i in B]
        for i,t in enumerate(weights,1):
            for j in range(i):
                num = t*out[i-1][j]
                check(num%1000==0,'basis denominator')
                out[i][j] = num//1000
        return out

    W, left, right = {}, {a:set() for a in letters}, {a:set() for a in letters}
    for k,l in triples:
        a,c = k[0],l[1]
        # Individual factors may be signed. Products in both orientations
        # must be nonnegative. Column 12 is already in the common tail.
        for result, front, back, weights, outer in (
            (right[a],P[k],P[l],N[0][a],N[0][c]),
            (left[c],A[l],A[k],N[1][c],N[1][a])):

            pair = mul(front,back)
            check(all(min(row[:13])>=0 for row in pair), 'product')
            for i,t in enumerate(weights,1):
                check(all(1000*pair[i][j]>=t*pair[i-1][j] for j in range(13)), 'cone')
            result.update(zip(*mul(pair[:n],rays(outer))))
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
        for k,l in triples:
            if k[0]!=a: continue
            b,c = k[1],l[1]
            add = mul(G[k][:n],P[l])
            sub = mul(list(zip(*A[k]))[:n],G[l])
            z = W[k,l]
            # Jump weights have denominator 2qD. T has denominator 2qD^4.
            moves = []
            for d in (b-1,b+1):
                up = d>b
                base = birth(b,a)+birth(b,c) if up else b
                extra = gain.get((k,l),0)*(k[2]+l[2]) if up else 0
                if base==extra==0: continue
                lm,rm = (a+d==3 and a*d>0),(c+d==3 and c*d>0)
                x=y=z2=0
                if lm and rm:
                    x,y,z2 = {(0,1):(2,2,4),(1,2):(0,0,0),
                              (2,1):(1,1,0),(3,2):(1,1,2)}[b,d]
                elif lm or rm:
                    t = c if lm else a
                    amount = {0:2+2*t-min(t,2),1:birth(2,t),2:1,3:2}[b]
                    x,y = 2*lm*amount,2*rm*amount
                unmarked = (2*base-x-y-z2)*D+2*extra
                check(unmarked>=0, 'mark allocation')
                for r1,s1,v in ((0,0,unmarked),(1,0,x*D),(0,1,y*D),(1,1,z2*D)):
                    if v: moves.append((W[(a,d,r1),(d,c,s1)],v*(p if up else q)))
            T = [[D*(add[i][j]-sub[i][j])+
                  sum(v*(w[i][j]-z[i][j]) for w,v in moves)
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
