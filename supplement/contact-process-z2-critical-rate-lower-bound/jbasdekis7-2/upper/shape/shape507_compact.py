def verify_upper(p=203, q=400):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    A little-endian bit mask marks the nonzero terms among 5863 integers.
    For these terms the eight byte planes of 2*abs(x)-(x<0) follow, low first.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[6,6,u,u], R,S[5,5,u,u], bias[terms,5,5,3,5,2]. All arrays are row-major.
    R,S replace C,F at tag one. At tag two use 2R-C and 2S-F.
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
        b'000010RR90|NsC0{{Roc@;^AY{%`W0%$8WUz-9CCr39Y;3sl81ntrGgo13VGp1)+$BIZ<6LdhI(to0Pj(OYfJ#&LFe9wPa?V1MBTXn%MrQ8p9G>)#8QOMAo{5z<^S4wjXgY5W6S6sg(+Q6ew=LKTXjL=s5Ke{l2{$8jcdC+DH!%V(oeX|03=9f8^(vnz`LaA1;pL#D!Mf*rr|MP-{xXYWFdBUQ6HBVh#aX2e<dStSOK%I0L^&w?a|OsmVD5lCccYk?aaByh@Gj4T0mLiZ1>b-5*aFQBS<P#z-^kC1rv)DEAa)|R|Wtl1hZ?~om(VFA#*-wCZ<oZ0CaNBTCx$S7~})#q=hw+8{wnI-1|lw**_Mjm|h#1^rho=kAZZ92IpkW<WoU1=-*+K)k}vco9B@s>Ei9u{WNqa;-3Om2DyTfB`w?mqo@H1<4h@R%9Sb+*R%?jOa15n(>Cl^}HE=mt4Dk_|-U8<M)^5TUeuA1flpw)ow`$hJ)EF?+X!ki?XDz#T+8u0&bt3Z1wgFZXT{kR<4Izg<(sHh(c-Fb1TaUjr>&;65Oq;KkI{)GjCf11zMFIA#0||9G>Ej+o!|M^z9et!K9cTgv@Aafvsqng|oeLQVu<b{xfZs3-3^sgxK=mAs8&Qw_=4nfgsN0_LL@=`87#a($s*16ZlwS%5N?*>mlm84CQ*O$m9YI%*ZFVer(@;#+(tS?qB{p_|@uSim$q6xm&80ZK-@wqCn_u1h11%v1bIXSwz=VAv6FBr#3SbH9VsXM%?6!>t%Q+quCc2#n;FlxI=J)VwY$s6i0QGEgtC2bi!v58&I@j-Hgd#lUzib;iqxq2ZI%8+2~@9gDS3hVH(3h59FwG;nh=OWH0M@5SV5NR~WOi8?}=3CgTdz$S@&Yf?Z!H9363HA<Uus0be4S0T#3Vg}wx%b%KCQEdK{plpCMjjF|28ID7^k_v4vE`bvPnkoQM)N<kp'
        b'^%yt_^`V4!ox<0xrdZ;WFatihll$uy#CJrk%=66n{UqC?=~oy`K7UQOx#GRB&_12GF)YfO5bPGmmnwb{_a}7X>2LK$rc3D)*ZItd7OC<p`dk`T9SsvE`Mcx4d&qcC2#oX}=CZ+!iG13eaVptuakQzGd`i`qof=&It+QyIc|$9}d8H^nvSdr**myCFKk4u7;Z%eAu)@(IA@5n{s-kC#rb0D~DLSGiYvtpGCAG!$ehB%&$V<P)LXcpX4cQ=<MxBe)pBoE9?i$4DndQ}vFd+*JkjuAc`5ragR$eW)eC<~Xzsa?dWu%K8^R<sTFZJt>n#?-!fcLSv8G(tMs-XPeOtL?LmO_=fE*rsk9BbPHYZ1$r+ePOQy&GU+e8qIv5g^S^M#yNTNM(sg`V@fJm+p=^!zPw1E<n24+~B|8YI1xXPxBn2$={pOFbZsw4?tJ&h^t7lXehP*9krwsfJV}T5`IqOs1@QyfiP8_fqdP|-91|*T9hh=)LwgQg%ez7=rMp^_QrnLzR$`HYb=j<BU@d7xx=_m5AxevdeN#j0ffh@a4NC*4@CtVS(W3V6Y7Q{dxARF3Oj;tG1m#P8g%k#qh^@Im(fV!7oCyKqwTNlkirqqHA&ZtkOHmTC3ce$#sYvEMvCd$u11AUT<iA}sRxB&2)e|Qsw7I^RIjtOu+`)6-DhP-a=2t!1)On^tY8=94DkB{r6Q>h#Pla3UY<vLu=45e`!7W>RLiC;jm{c~g>$i&;}PM8MEPfAIJuHB=<&d&GT^M?gO5P|HG-y`C@(g7efNmr{9(-Q@YvJz2hV($(zg!Qg5*}00L7L1I`<fV4m0=*wzD^u)o*Jfj}hxckBM550SuOv1I5<7Q8<AXKIH<Qx=GqyyrUv5mACvDCf#}8E{JwuzI-YdA85{IA|m`JI24jE-dkpt)%t(U)Z)m#_ubo~{)Zd43a@XW-`@#mdQQ*df481Kr*;xO!RF*z'
        b'P7w?((e?j}Wj$AZUa}#pCmki{maRB(M0=H@wqg$xhs6ZF#{tp=Ev}+B;KC`_;o1B(j+;MLkVaM6fn&S@Mtt5Gx&fpW$bTP*)m~s8XYanpL0W4jBzqx;^^QSrnZp$rk$7qZb4B}6RTako&k+bvGk}()0jpFErDgH~pG};8MF!=dOL+MeJ(<$Asmp{1zd;h?u|Rs7k-eMubz7@PKm6+gR~A?Sb*sB_3EUan6q--|?%Sg~5Nyo*WcWxy?b)Vkn>9A}{36<rcKDuo!(2OtA4DNnU$E5Y>-8ng0GBl0)vfU>{UgfD9DCm4E^Z}2ihe-$@plC=1;G>ShqYisEO^WKCohnJU`L{8l}8oyaV2$|GBGBG-Bx}J$DD2K841cU!p?ArPGjN}rJ;x$stMoOYPjWzC3}_=4<H8y)TB1ay4CjvaJk#OHod6iva|*H6v6yE>u|0VggbxxJ=#|)%!Z+GsCBb7sU+aRJq>i!zy=Sy;V?VFQIji&kIy%jZzTt&U}jWAnuMm>ferkek!D4*cmQp}uQ&ES!^Ll!U7}9I#kk(yI!qUwU=jD;oV|z7=tI9iq!taI5&bClL+|#!vrSM;H5~k#{o^${H|}JL7bO%Ki`oUpEX&})!s>Ik1+FPuN`8!|*oI>cj@orLF<vy3^XJNiWlw?QAKD!uC2^u`jCFj!g{f*E_~}@<{M?5MF)ZVml<wkSOmOd~7MZKcsY2X=>LYbFU%8uFi@~vICMeFvEewWpyV#Zwm2tshCd)|MxMAw1Z*5gCU+sT9Narc_6+b{wkl~5Gb9V0ui$X_cLrDhwmLqH@8H22NY1vB#GO(^V!Pob%De<3>zL6<Sd2ywwEgfQsS%ntB>xB(5u!T?S#gB)Wv_nD&<UOE4L;W2nX7Z_<T5iDUX!!eoEjyKif{wU0AB`XPkupSNy7%Du_r*IOv9z)i<}jE<CpSO@zS~;e$_8Kq^8W;^{=lU!oZO%~'
        b'jlUBzD5ehw|HPREN-?p=bq|m%l&PkrC;AGOs7DU7G?&c4YH`w`_loy49<!P>jjRWu+Dw+}W0S$@`o8HwJm?3R!vka+TQIC#>mAN-{*KcW+16gj>}P&$!WR0@Je+kvC*Yg8puu!NOw(P+HcdqZ6+olN#R=&5@^GteNX}>BvH2?QO`9iam3>~aDq`Utev!aU1H3Q?T<|^G2w%@F2yjGU61$wLnzBy;e$AnzWYJx3fo@(UP<&VTn#z0e1M8J)nKoK#z!r0KE%B^*b|EJg{hwUIe3l39idB)?H98<Nmj#~U$j$6SWIS|H;mO)cHP<L+5vtLptQ5gNgK{A;7z^W2j?7rPk8d1YLH??`X#77v_}ZsBGe<Y9GLijUaXRCZbH=by*1fO_+1G6&*m`u&`OS>}_NTF&Q79Lp{rE6!J#LZkxK+&YXh30+aypyyypNR3{y_LoSk1qrrbJ58Wfq@eHlPL#868Z^CUc1kNV)Saj=gsw(%Z*vvqjIEOGa1^C&xKyOE#l;dw~oNAc-70Em8wi3ZnOAb4IkebCC`k-^|#*vM4!XA~^UY&qWKfle<zNA8mnEYuh|6#1UwevoG<j$A5JM=(syF@S$9jJvpweRmp?(*YgC6mnK5#Pq1`M2yj72x4HF8vt;Qtuwzcz$EMmm3!=Tt#bVpL{A9HJZLJgLvvj+4b+Lxp{ho~II>KvFs<W-fkm^lBTh@>^y5^Wyp-D-eso=P!3dZO$PKIbC!pgTIGPO)cR3G750j*5uS28BN^e&fTI{s32(jCNaLAbwXlQ%c9NUh}xvHB_6lBzilYQSO7@i?3rg)lnM>dHJ6u2{z{voTXl%~N^3%)%gkcA@sB9J?%+%?~oLZeu}?5i+<UqDbMrgSXimNs^RvZ&n6K+!;i9b-QLQftkvcw5-9}6kVvRYR1O~D_NO@nvFrV{ZDMq7Mhgzp|foAc?vZmnV4SMHX+3CSaO<}3)Ciu'
        b'mU}EDq8s&4g6#y1?>rm1%q|O-TCBm7SJW@@*U_&M@qBGFayR&ru<4wwQ!)R)>L4z&+BsZvIEOaaJ;Ak+x?yK)K{acKs%YD*ulS-HRi`?V_t|>h-NTPG5U9X)wJKhLdF2EfDtzf&h)8R;O2m^V2tU<j0}{Xn?g4chx<gR=O42vt!kxzA(e#Ig$u#Zsn^<WUb0N8XMLT^<grYBp562RpB0U~$Q6(-f%tACO*3*X)gMw+BD(udaR-LVn!CiV#w#^nxfP_sW$v+uURcyt&$H09cmNURH5%;nwEDN@=38ZO%1j|<WB8By*$-SLQM8glp@&;PMhPA?NKi{XnW+_iDN+-G3-IrFuqvBT+x=?)&EW|Ca_6)?`o%aYB5izFMn5gTAHWu&e3NHd8CiiH%yT;b?%&DteG()Ditzfv)WLHHPb|<AD8{kPG2Ou?A^bAG1`=QbJk;rj3{yJ$_HZF611urwnMWLF8ra+m_5Oq8OhpyOdaS5P0|17sLS$$;fn_A)6Za@!WB=CuW!Ukx7Zq654qQ()qo+su5f>W|7Vkek*%i9C*tC7cCi@O&asBnlpJ@B^nx?9ZWYQrK>YjiUV&j0|fhgO7>)Wtafv}5}D6!%wO`>eh2mu)TS6Q_o54C*||wRSV=Gp>B^I&jk{XGF@4*QX?Dn6pQ~#)4-s{j&TS5?Z1%q6%^7O9tdY>@WpxTifmZpqxl`7Q`NPEUl@pA#ztGBwgyOn)u2LY(B;2gJh199nTKQ%R;X;wI*=2@-W_p;sK^n1n235<^c0F=MeTsj%SP-Ot^~+B+=o%*Z@(wyy`w@GQ~}+-kB<N$%1Qa;<`rjBbSp-#-+HGQPQ@$hGZ0H9LN<mif{8mADbIf@mG!xtV)BOK$!K^r~qsX{!zyW;Mw!*IrkL&pqKMU*cf)MPXK}Z>J#<}k&;dhu%@~__2_QerAw=Y^lN1bEI_>1bK{{z+i&p#<wX4%oIhuA'
        b'8)U_@G(qP)0R;3PxCQGtLL7_I!ek{GzO0X?xZRcCNsK%J^>LlaeU*yHEU!aI*V~u;<34C86m7i~eWfXU841MDPqFHmwx@>#ME(=E7{37kca>2Alcf$~Y78ac=ZaBk|IP0VVye53sp5EH?YC)b?@8kj-yOwTf_z;$O#J1i;L@jwyjye`(fDG@N<HUF2H|Wu%{}zUu-7+=jrf(c{We#dqRCV9K)k<!8Wc1yW$H4*r+=u*{*2{9%a?o#0%}T6D^PQxJ3^5X%mC{a%tL;l7s_B{lD1!fM8LpU2qyaUq~9PYc`0XX8hrT~<F@5Kr3j;lJFs{R1bI1xTqSx>CrF#-YJ1UF4iKxM50dkyOpV!WpPs=5V<T&vgOtPEd>)m>nNZ_kk0&>?M&+CAZS?j7Ep`=)rODUy-st6`pmh3I{Vs0NO#g9eldbQs49-MnTBH%>9e_~4m%p1eLu(~3>*O9Y-2XR3Rdh67b|hUigbTK=ds3bRmx8=XyEA+^dMjqvusMd~?_CX-K~ke$`b0&Xp)yyJi(@@M8ozxdRYKoy12&CHH#Bzh<1pU2(Xhm3_USco*N%U9(X5?x@n%rZ(`zv@!?#oLw#JFZCD-k*4acpddefGYDki_V;H7=v_a1f24lHL7j{lM&9FqW1AqY-#ufuFg-eG-xen8`2O-MHJ22>mwlOTF`MXGyxB|W{s(VJIKz7s;MZ10M2FnU`>ihsq9^=_^pZkqr>6Jt+<xCJwHk3ZWgm?wGdL_2ZX$~O+{tBpMSQyMP-s?;CKtBOeH7B47%7S3;$%)e;Yfp40Vff=*IB+a{GVBIAM5$WgMpWrP=Nn<z{F7+{mY6~Js?yt}R)~Ie4uT#!xP?>u5hZ&2mH`ArDGYJu#sFOiYaq-j4(BYk4-Rx|Sr)$K_R_wa}8aB}opHoK7pmIN0+%|S{OJuo1_iy%X>Vx2Y_7uoMIDHWB(Yj*f`bvm>Hh^(75I<a`'
        b'_Ph#;firHD{TPHbQ@uA~Q3NoUp09x-<KfUZ^)Xh;;Q`|eRDV|ZT0=P6<wvh-kWN~)aU&IRJAej9ne+&%c=&Xb{JTtkR6#nMbycfZ`W_fxgS2Ivy}xa&H<BxZ4`ZvnsPoVUd9OO`-L5|R4*ybDDF_p&dfGLt3!)r;^IQ&Y^vIZVzdh51bhN^@_uf984%2PP9{N&S+)+tV{T`-P-@}`n$>jOJ%NKcZk+H$qMxCaBfdX9k5qHcy5K<p=f~x2*{T8azyJ|U4Ug`A*LQ?%Nvb9dgXCOIw8F!snsvAx_D}v)ge{jNe<RI)~?&`s&oJ5ax^-Nqo#5ibOPJW`vE@{psfHJdCUtPW}@u5op6}6TYoS0n_jD*I*&Xrv7>~+pccVVI;v2dqliIU=hm~H_C-(mU3!=|*RzzD7BqsCiQ4@H9`l(PR2Zgwf#k;sz*k-;@OrDPvX@TVVpwJ8&X?8ghyOyL^#!gwgj5=B0-AT6fmw@s-X;}nIlsoHk&TXRB#BA)$qrWnd;knJr@g_BZFbvuV>y}}FAl%$8naRTc~xAH|5dyO(z@PO33ya5%=njV%>>lvTIOu~+8&}USx)psnf+<WZux7B%c7*xSln({P81cyLmQmHBB{V<~^C0EcKbM<=6(_ZZXLQ^M!(G&jJ=~#fOJPZfJNuCE~mO!y6L4+Bsh|c&-a*go4OAt1yQua|1*Zeq|;Ui5jB@Jan!j{1dd}gY5*|VL5N##2{Uf2mehhb&&f!fr_mssR1>r(CeS;wQBD`|QU{`;{=Em7u8KEQ$GzD(!GVe>)@QlcCRq1MM!+v!2%NWq7w=lJPVqnAkB!L`@d)mJI|TaTNqsPGZy-ae8^n5`UHFSV+IqHECtBnP$&w2M_37Iy(H1-;gC?>E1OWCld~j<O8BQT|NZ&ff}y#nWgmXj;-1NW4npS=>xOUwzC$`VI`3vWuJfvK1k*N^M|2?l(o~<2(j-WhTXM'
        b'f27tksA^CA#5R*!X_7c!T9_gMoQ@Mqt|PEjEh%L{<$3w)NDA^M!0@Ub+i2eb0u-4lUaHqI#7lq*q#>(EIXh&FSp7|`6%z!*&$}Ap@y47P;r4x>oC6Bk@B};M!ORex-0lpu)G5$96!a6+K-0<DL{|Vf?AE=DT+-9o7A;SwQK>aQ@t$mO{@s%}-K_KfY>OaN2lTj4c@kVWG7wX*C|5a6oo<;5-kw?fVbxk^6jazya4-Lvp#=KtLeVmnv|UvCbaXcPW-#G1KyPK=eedK~{EXV@#Ty2M-40thY&k{Ui*jBv=zEy3hU|{3sv;1nCx={vGyV!JfehgjwHyKZtGqDwplETjSfNAj6+7JWXb}JkBF5~-^I!t4Rd(l|H)27L6i|_F96>Y}3~i0J({b0#@0+{tXH0(JdF<f#*<NCFu$oM1<+y|*4CjTt&_Qa=$ox)ZPyd-&l4yf`<TdDP{b7}WC~8!bB|$fj|LOn+Bv)J@onhQq-;VKn2DN^>$!QVmHQ>n0IU~1tn$g@VwkjA%^Xu=ue8)>f=cE=-;LtrUX(xokI{yNRE-&M%UPYaa9R)J~!C~2smvKjT)Nu9wK`Ywz*{=(qB6Uyaf^BjFn`EjQ8~jefY&*U=m4PCp-U;rO5&>;NOi;!iqA=)>BLy)rIqKrqXKlLrch7W4OQbPMeOj6i6NlK|Z+Qm8(bkqIqueU&X`6E965x6+d4ceG=thVF^EF3?VF2p>EMV+ZxzM+TV9&#P(<eP#dW2{Bbt20#R4|kgdZB1#3v@{1iBo(~Bhf>TqtD?|6yX=1)Yg75ip$Uvyp3@p`xX1z4;W_S-I*_L5vXyx)Wt?Mwtw#8CaSk84fQi0DlGavBFaTQ<V&jnO4kn<#A|oj(`o+Ik3{+j1%)u&bNnx!ejHnA3%U4dvdN0Pi1ZZou6gKLYP_`3KujPlCl@+%96Rp-N#A5!94i4^9gN?RG)<FRO`WMLU{ZJg'
        b'*LCtR==3=muT&!>4>#x3obp<~dHZaFQ7_1yj7LK;q#q)Yx7LR=!kEX`b}=(c$gGs-^?@4U9Y><F2Lo=7^Y9d^Ht;tve4$X*>eUh}!O4v0hftLmZz%H`Gdn999BXczS8r#4`L3EC-NKdtSsHu~inx&dxQAHBAGvrQov2WQ(Vxy(Aur|TQJ#LUev=atE=~L&>YCd$0mPaoWccuteM5TY>AR3X>|C@(&KacT6A<+&M)!@SN<LFO4o(O>(G|4tKu0tEtw-+#4B0*D8BSL1NE&jv+je#Ch-#gwEw2yTfpOsE5eZPBBt>8AhSa1qe2XVd<9vKD40-~AB1|v9;U=V$A3R%d&J7v~Bm$Rfh6k#@Iv~od5Sl(y$9%qv1O-H-En$OEuVC_7+2A)ZbIm3_10m(kcg=Vh2-N@t{EaG)Gq>A!YZxEcz%QhZdVBZ6q`#(&%T7hTh^Qu9&$>g<(5kLR6aphvT`aK?+JQR7<<oA3%P2R;wb5$61uwYz?@GIJ=@qti5PgUi<!G}nsk6Ud5{SPGH20(ty*`x|NUc<wrJ*nmd|IB0q$Y=5_srM+ExCHW5Iqx2u<|on4MS->mPKA$L|+kA%!j6ieE;<-*u;|7lzf?g?RVCaH4h|oZl))9K4l@Jew)(Y6JU5M<OB8f9(A@vC$B&ARP1g+%vfK*&!*H%7Nb>m{2SaQSLW;C#<X=IzS~a~VO}fH3uzhW;VGm8AFuy;)ztt'
    )
    raw = decompress(b85decode(table))
    n = 5863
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
    letters = range(6)
    height = [0,1,2,3,4,2]
    C, F = read(6,6,u,u), read(6,6,u,u)
    R, S = read(5,5,u,u), read(5,5,u,u)

    def physical(k):
        a,b,r=k
        u,v=height[a],height[b]
        return u,v,(int(0<u<4 and 0<v<4) if 5 in (a,b) else r)

    shifts = ['R00', 'L00', 'L30', 'R03', 'L03']
    terms = []
    for code in shifts:
        way,i,j = code
        check(way in ('L','R') and i in '0123' and j in '0123', 'shift')
        terms.append((way,int(i),int(j),read(5,5,3,5,2)))
    pre = [z for z in terms if z[0]=='L']
    post = [z for z in terms if z[0]=='R']

    def bias(term,k,l):
        a,b,r = physical(k)
        _,c,s = physical(l)
        if term[0]=='L':
            a,c,r,s = c,a,s,r
        x,z = term[3][a][b][r][c]
        return x+s*z

    for term in terms:
        check(not bias(term,(0,0,0),(0,0,0)), 'vacuum shift')
    colors = range(4)
    masks = range(16)
    adjacent = [sum(1<<j for j in colors if (i+j)%4<2) for i in colors]
    slots = [[(x&mask).bit_count() for mask in adjacent] for x in masks]

    def birth(a,b):
        return 0 if a==4 else max(2*(b-a),int(a==b>0))

    def symbol(x):
        return 5 if x in (5,10) else x.bit_count()

    def label(x,y):
        a,b = symbol(x),symbol(y)
        if 5 in (a,b):
            r = 0
            if {a,b}=={2,5}:
                v,w = (x,y) if a==2 else (y,x)
                r = int(any(slots[v][i]==2 and w>>i&1 for i in colors))
        else:
            total = sum(slots[y][i] for i in colors if not x>>i&1)
            r = total-birth(a,b)
        return a,b,r

    def arrivals(k):
        a,b,r = k
        u,v = height[a],height[b]
        return birth(u,v)+(int(0<u<4 and 0<v<4) if 5 in (a,b) else r)

    keys = {(x,y):label(x,y) for x,y in product(masks,repeat=2)}
    edges = set(keys.values())
    check(all(arrivals(e)==sum(slots[y][i] for i in colors if not x>>i&1)
              for (x,y),e in keys.items()), 'arrival counts')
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
            check(a>0 and b>0, 'tag')
            tagged = H[a-1][b-1]
            return [[base[i][j]+m*(tagged[i][j]-base[i][j])
                     for j in range(u)] for i in range(u)]
        U0, V0 = block(C,R),block(F,S)
        h = height[a]
        U = [row[:] for row in K[h]]
        V = [[2*q*Y[h][i][j] + q*h*(K[max(0,h-1)][i][j]-K[h][i][j])
              + 2*p*arrivals(k)*(K[min(4,h+1)][i][j]-K[h][i][j])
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
                    entry, indices = l,[z[1] for z in pre]
                else:
                    entry, indices = k,[z[2] for z in post]
                for j,v in enumerate(cols):
                    tail = tuple(back[i][j] for i in indices)
                    result.add((v,entry if any(tail) else None,tail))
        Z = mul(J[k][:n],P[l])
        W[k,l] = [[Z[i][j]+D*D*J[l][i][j] for j in range(n)] for i in range(n)]

    # Lower-bound each x dot y/(R S). Round y/S down. Round x/R
    # up for negative multipliers and down for the others. The absolute
    # bound Q*(Q+n+2*len(pre))<H leaves room for one packed limb after biasing by H.
    Q, H = 1<<30, 1<<63
    check(Q*(Q+n+2*len(pre))<H, 'packed width')
    tested = direct = 0
    for key in edges:
        a = key[0]
        X = []
        for v,tag,tail in sorted(left[a],key=repr):
            x = list(v)
            for term,h in zip(pre,tail):
                z = D*h*bias(term,tag,key) if h else 0
                x.extend((max(z,0),max(-z,0)))
            X.append(x)
        check(all(min(x)>=0 for x in X), 'left vector')
        R = max(map(sum,X))//Q+1

        def pack(values):
            return sum(v << (64*i) for i,v in enumerate(values))

        tops = H*pack([1]*len(X))
        rows = [(pack(v//R for v in row),pack((v+R-1)//R for v in row)) for row in zip(*X)]
        for k,l,rates in cases:
            if k!=key: continue
            c = l[1]
            add = mul(G[k][:n],P[l])
            sub = mul(list(zip(*A[k]))[:n],G[l])
            z = W[k,l]
            moves = [(W[f,g],h) for (f,g),h in rates]
            # T has denominator 2qD^3.
            T = [[add[i][j]-sub[i][j]+sum(v*(w[i][j]-z[i][j]) for w,v in moves)
                  for j in range(n)] for i in range(n)]
            for term in terms:
                _,i,j,_ = term
                T[i][j] += 2*q*D*D*bias(term,k,l)
            sparse = [(i,j,t) for i,row in enumerate(T) for j,t in enumerate(row) if t]
            tested += len(X)*len(right[c])
            for v,tag,tail in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
                for term,h in zip(post,tail):
                    if h:
                        z = 2*q*D*D*h*bias(term,l,tag)
                        y = [b-z*u for b,u in zip(y,A[k][term[1]])]
                for term in pre:
                    z = 2*q*D*dot(P[l][term[2]],v)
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
