def verify_upper(p=13, q=25):
    """Check the square-lattice bound for rate p/q per occupied neighbor.

    The table is 1249 signed little-endian 64-bit integers, with scale D.
    Its order is r[5], K[5,5,3], Ktail[3], Y[5,5,3], Ytail[3],
    C,F[5,5,u,u], R,S[3,3,u,u], in row-major order.
    R,S replace C,F at unit surplus for positive nonfull row sizes.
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
        b'c-rk+XE@ex`$tk}kWnHHB})3K$ZS!etPn*iGf_sNki8>mk_ru3Eh{54l@eJcqEaNHlClcV{W%@aaooLlI-dW#|BJ_)k8@x9I'
        b'<ND45AxYd=(4h~%+EhppUS{9%?7J)Fz}F^yoCk>Js-`=EoAx6f5}H*dB`xZaISx>00Y^!p4mN-fzv&<)@@?oO{49{`57q9!z'
        b'#$ez+LNCsI6z9Ps9bA2@LG4kqCjG?rlBgYZ-Vo#VUi7foH;$b~3`VWNP0Hlwx4gqdja~40O4)?+N?}D7Fi)W}uZrWQ-sKx%P'
        b'IkBChfLlAetW41aaWl#hX5W?D{zew%lm-Z}<q)$KWexUc>RJ%hMrMjp9{yS81v0C8D)=Wa*bK+U0NY7DGCyjgoD1C5l<7sCI'
        b's$CkHM8Ca}wQ3L$@UF%nYzk0t`GvcabI;QY4P-$WG9O~~IUkCVCKJ2T3xH5(vsfa5dUt9$KLG9lU5!ZDlyB^|}`>YG!#=t8='
        b'PalghaOy9a0m#$iOP*^paN5W691#XC3)$Jk&OqO-w^B41Sd!%CJ00V`q{19=`D|+Usxa{0{<98<%cHG$8*#Vt-zr4hi9(Gp;'
        b'ddx}r6%H@=8kI9XW)aA>x3}ghKn>VPh+5FpLT;W10PF7xX(ws2iqIrPd2o=O^bm+jVB*YWgtg^#3jVFSYDW}#K6jX=j@=TWO'
        b'X3}abM?lr6aDL>V$8I+vI+J9pWZjYMY1kz;6+K8T^s^a)(*}vffsQG+dd&KwZJkBo3^f3#Zu;H$yA+-3$hPd(XK8^tKlLEAS'
        b'%`IO@m4KyL@98qi@;>=<5_?ZVR?z(3exu^;UmyDxkX{D6$`I`rpI;`%c9zrAalAm%qiLOcZgxx12yFO*jQgZ%6FFU5R2JKTJ'
        b'XxV5Wq`GSAE);|mWZ=I<>0ouWOml^!mF7kE<-_`a2jgR#wrEKsA1I2E0Gw>^i-BOJEZ`E_gh_k<7bvF9tA5-Ls@v(|zTZT9q'
        b'4nE7_C*_yeY0$klD(nzPa7jod_({_&>_JZvm_>1~+j2O8U+^R1FyhMV4rYR%rfHLkcte>}l`yVCwi_!aGw_;%ayjD43kgMm-'
        b';iE341We2g~Pxv=MLS2xbY9pYJ-32pZLx2FJ=*94Z1t{?r!SWnUq7|pI-F%2;#aZ$WdIC`Hi2@Uj;oqQK0(aWHt0}UcFfx&W'
        b'lOB=A#&Iql`&Y5vO#^hi~B5meo+)rCcwa5$Bm`Ks5Zj-IwAbx+lyE{<E@zZNPs~7axeYdrtM-1)ojsMlAUKlGpcwUwX5oh~<'
        b'BO|NHxY{+AnE={hntHuj(7GMqD~WBp%MNKO8mUR>r;Z(xjy#6xEOnzt3v46`wxXy>KCNPe+h%<}reU*hmv-jvom%0Q7F7ww^'
        b'^9Tbi0g5{I!4LX;M#wKt<Z`Zu&F7UlwHvi#g$YAI#>`u4k)qoyVor&X>rK%!g$8QEdW5Sp&{A&d@?O?X6X>DSM-yRN?Cg^S6'
        b'$>jk*Gmd^gMCVNRbARCSIa%|_Ue@&$<VL%k%$WTQ2w1y-e{HwqJdD=_&4jh&zf7wc*cRdt3G`6UqIUk<PRPXdJn+?u)^woQu'
        b'$3a@Q-b2Y03*tWM9}|D4FlnbpV{pu0RKl%56@zbFSfzD3i|3owbZV+%ei%dYgdYk;XDfE9$5@OX@zmz%=h5I?=ESe_sq{7g<'
        b'eAN=WU=>$|r7tzxVNrlj(ew`}qX=)z2=EKwhep@Q}G5GxFY1yd}O9oWTF}+Qjm|S$|TTqBF<-vaTwtl_x^JwXC7^_h0m)&D-'
        b'gGp4lhr#O%)^c1s85w{GAcn2)u8=I&vZTRuuW0zpaD6Y8&ANTL(?p4U?~={}#S!-a8oyLj3VSk-K(3q2L~9vSBN-m(VN&Z!A'
        b'KKR|!H@^vxr>x;<mv~E-*>mi@i!KcY=w|0qGKjivPm8~KFC>OpA<Eyo-MG^Ahl@DG(F1SBA9(cCPKL>it+@JF@`|;GALa3%W'
        b'j5LX*gkNnB&~SaxUFf$-R}}(V_7`tswhNAsIf{5nr+D2U7r8Dp1N7jCxIE;XZQiTFf1LZ)2;*p`rN;t!>f9CyW<M)qMyk+0C'
        b'8zje$_o~mUZ8c~VlIMwQs=YwPOPKW#oWHkb`=J)x!}K6G}M4z$NB{^psVces3GpNB#lFex487n9?-9SF63Yx=jYpYG0&sPi{'
        b'dw+GcF%30&a{y6!G7zzrqBgO@EVz_B-E1zYecR-8cG|^=Fc35{S4pEdhSadOdaV257(Xo;Fd+ANIHAGussno}=^S{=L={K(A'
        b'zxA9Rkb=EHEXtmg^v1g#aHnvd~!HaM9F`g>Qs6|<iP?H5+y3yf870{YEyoCm&OgkJ~fuR=*zK|egGc$L|1vi&hUe^{3JWz&4'
        b'mlDaaP_EAhf(q|U+t%`eL|H;E82l2Dy^&W#xD-HYO{5@x3v=t~<ZdpzG{52M!o%`zjDPOD|rFD_n5-Y}h{%~J5&7*r@<3(xA'
        b's{%)I6XfP$#?NRyiddJ?{xLsT4K(imI2H0pO#vt7`21;0O`)$Jx9cKk(bl5@z=Z>os^QmPnMDS6iYuoTGsowvFOkD~D;nXI1'
        b'>QaR>K61rvVTl~zY;mtVqmCLxEtcP4(xD-{K0GuN9Op>*1a5%dwmk$K>p>nJpHfEKQ*mof0Ku=Iz{J5_PS|5C;UY(q}!1P@j'
        b'DKVxH7Llw^TjaSKoq`7{Go|z3=fK@slqtLVr@czB~Ymef)3|?VnT-JdA#unPk&Fy7ovt-9tK_dS~E2p;>IkANM?G>V5EYo93'
        b'ngxfJ|Yf^T54Y8Y|X>@Mg6dZ^u2V;=vm3b}Ily=1<f+POPOSORnyo9YL|=icNfN$))AaXGu|a6SBA4z~Zry#FUR&#ea92(!9'
        b'FzBsDH7PS3K|F?)|)par&@ueR8e8L?6wDX#iKuHxnEy#riKExw_=%zk8-(NVK^Mb!-<2YOJC$=_x1^?yeI~$q%f4bOFoz8&`'
        b'LUb?l>)l8O>dYAGhu?K8O=S@`{X+!3JO2HbqM-hs&f(thGmzg~lzj?v$tOz3z-Nyy=)}Hr%o%!$c9h>Xc7@!yaql1R3-2}~Y'
        b'3RMy8(0OoyS#@G>;EASoT9sk@}N6QzOn&L?!LP4$NtVVJcxTzv{aSwaq7?Q%=zG4i-(eE-|Upj*1(Zn-{%wmyZ0H|KVmXsbi'
        b'e9Y?P2!ImgSfWe<wxHyvBrX{<g^+dRd`T>A)Si!F4n~=6bYl!Z#XA!2g4T;r>7qp}lW`e3}Eo=y#F&ep<h+>#vr;UWny;A>E'
        b'%v!|On=9=Q0&xJitRMnk?j_640!h94v);b&^a#h1`uE4Xzt<i{gRD6gpIo-cy=H2!w>AZRaEF3N8gbk8+H-2Dz$^=W=&)M@|'
        b'lERmqRYJt5Hp-+$7Y36wm54=hIWd=I5zQ4C96D{<4;{fbU`IZyS%Q=2OK0G}xFBkl=1b&2_0_hx@qPd5ThdWWCy!hv8fG^!Q'
        b'Ez_f-&>mKy8J<A4iuFy*@qG*`DZi7is*VGG7dP1r?Ef4R1o_e7GLpZY!%OiKpU8~2!&glle8-b-sm>6_Bb5)o{hdW#h?A@xM'
        b'(<*UTosDra^hVh#?dN4{to5Siav^<fB9Na{`-BB*C^drjyx-A9X6%Yyw|$(HDDZE3}OVqH{h(az<LRul#vR1{=xcRh&xkCm+'
        b'Awid-oPVZ`7#l7VI9{w5$OJywGT*I!xaBT+qjkZ&Zf;t@<O|;qPm%v>w`h??Av0(8+2lmC&2~-RC^zO{Kk2G=Cw6vXl>*RoM'
        b'ac*4iJXyu*5s6>>Jc23k*rV$w6fPmHOf@v=!9M^{T1NwiZcYDq8J$$EX9&zC-q@fDNzKz^bqh~61oVmHJ=+f4|IrFjS*Wu-h'
        b')@G$MO)j{9rI4Lb|6^1;-I+B<AyRNwom^pHaA9~Sen<x)3?Nr|n1CJT%0^nbC|6KsS=9Uw5?v|_?ehWXY(S_aM3mV3l!vA!e'
        b'w*lbmw+nNko&VTvrHOrR$WQlf$JJ=cBNlZ>L{mQAS-1cwe8IQ`<5`<*k%s=x_KJ+7_Gi8G0)1QBh~_=R{6+-$+q^8NB987z<'
        b'vq}`+7p+cU8_&FQa$SW%Sjs$|GkyfI_Qa5x{{qsv}rWrNK9^ygx(_;@w4!o_w5Shg~g-2;h?Xv>2QKpotg6;xbKuF&4adhj1'
        b'cJVKH2?r?wYtH0sC7fsbc)iqylb0-kQr#`&vfDax2hsL97<#yOu>afb;X>4+0NOcz+!7<Hh#uXz%Pe56VkbN=x?vw^WDH`&M'
        b'G($8%_JPocFM=A+2)H#bnoH-YlM6P*_R=x1tkVm;cSAQZ3)_7+2H=pDhSc&`OGPd$$M7wl=5NO{W!Rk|<KmgR8KeNZ2F9QGw'
        b'Udnlh5-O@A&Ja2S?+G&5pTmf>COQH8@{YGA+{HtLwn(mQWt07}LU!+COLSAb%M(0Za{|>r`<JtP!=$;OJCr0m4rP&9-7vI@>'
        b'3-+oj&1t?eVs=xVKtjnz1#+>lN?Lcn+UxuvH;YZprFXIEN3#F4?=s5bEMG2+?~h!^VygGM`#942`t(IZ8}0dgsmztm#R*PVF'
        b'rS>cJhX2|PRV7Xf!=k?2{&KfHXG|izvkQ>ddI7u*av-8<8gV|W^ESG<_T6bE<T>$nn7>R9GC_>m+2<-4qhDoXffgyoEQ^F{J'
        b'9=SBq86MBRB>8A$@<!vz=7tOo!ZWL2@em3}jdleJq@V>X>hGCh*hxnGn7na_O@9DF3sV8tGlbxXlh+`3dxq6oV;{Pa7CkqWk'
        b'm~7wwPwm*F%|T{q))LH}&GnkmL-DE1ZQ?Hm3{GNOL0T`!8bx*Katfh%~X)YAINe{KV`t4pMJ-9Vv!4dhFEyqhRLpFBr{>Yu~'
        b'A=-n0Hs51xj&4{nY@O!ginIrJ>EAe1DC$xUj_l9%NTR+2(yR)w^?Sr>f0>Fhu(`da^EO~#0>LH?c>Y)Fo+?vk08rPyWdIwMJ'
        b'bfY|~#)$aU3pMHf^3mm|JU~J3dJE;_OKk^$b5>n@N%x4uOxo|A73{yjzr&(J_vNnS`E>7O51K20-&4A|6!brjwq-*eP-IN?+'
        b'}%f39f1GOS7Yei#o0A}-#WLXKL?JyI{lvZeUWxQt$XPQi>ThT`0+W|2`xTLd6=!+9lCe26S}EBts7-S_cFUfngOjBPF~7S#3'
        b'Owkp<n#L=5HXsX)ACAwC07qa#a6O(w_pq7f%M=hCG6={v+ixc6(`E1pDV-h2DuqVO7{g2)%2-I((wOz#aV5x;<>5uOHF4hk<'
        b'YIkQD~)c}$%O2I9`D)ZQ0|J~l!wog5zpdJ(7m1E3X0pB41Qo~ld*3YYd$es)y8X${qV_U6%fw(!ths^dE-?U;ymN=z|_`Pls'
        b'x@5sKiJ#rGT`AzsYYR6FYY_zvAxXurX`kbA0kjIMK^-vwqwALE_BcxNQF5#Q{_$lOG_dZ+!-7_mm0ci4L*7$dw8Ckag?{-?|'
        b'fG)e1QcLsC%GH5*pA{5oe~aI@*a|<(3p(W4Xn*C)f##4s_6G8u2S3qyvT0dtC;Z<SJXb^aX3qf~wDYjBq(1zQt(_?dex2xhb'
        b'<lASpJ>y*{Q8v6v+QASsu!%-(U3y-(9v78ZU%z1f)Ve-47UQ<aqdp1eKdNa(+K(nc{QZ>O@2xf=o!5)b)d(U)IJJ&Pw#LMXt'
        b'93%P|yxKrvgCBCfr^Q`bkKrE8;0Xu+ssZoEx?P?U~y!D1>=Az0bFU@`i?o$D!AFuZZ%#w%ch-fy2`u+QOf;$U@2w{EVvT-0j'
        b'<4O&DwLI)wJID<t$_JZj?)yrFv6PhT_GX`VC-raHyb+{v&X+LlM>zDD;62gtJ<#r84hpLM4eP<=$ZNurPL2g5Zcpj(cg3!rg'
        b'%vVy+<ac0?2U2USOF4di4ss=5Y-+vzEj=EGgTRbHXarag|;-owz+13g696#0$fDW9rd^dCce@2&`&Z$~fF?tv7GHj>$8rIyG'
        b'3I7UnzNCYHKREX}y@Od3>Af~onUc&LzceJz9eNg#Q8b@hEo$go|1HrmAMx*~-pmIE54k*K?tk2UmCfk)^k=<N7~cZ#Ji14@D'
        b'~_td&v1SYoj>b87#ag>R(esM@%ftiDdzZ*;oErN_iLgm)vxpPbm-k~Hodf)>bv5BSAjAkl9kMMhl67J>AgQNneJ)x$|H2Y74'
        b'bZ!I<;r}M0y9d>+>GMI4MZlya3;cz4<q@AHlxI6t5t-#uoe^aoQYIKMyaBrE{rE+X2}1TkRXO-IWU4K=6;73se8*N!t0L9n!'
        b'1pW1(j#(=-Qq`?v}zPc4&lqI+QqM|3^2AOE1TWZ1E)e5LiBopglqlbjMGCHk)XLAV8R))b#z$UOg}55&qL-?8aX8Sv%L4c5@'
        b'xu}GNC9c@qJ*YrDriHU-gXT3i~`FZ||6-~_Xee65w{&8;9@Bx2bngG=UZs<FXz+d=X)plT&{m2()I}QaOWz2hs#|_$_`}hu-'
        b'!v7-qe1GVj(R;I%>iuin={+iFp=(C(Q2(zy%>9^Vl0@TbX+8KG`_JijGrbGu?P;LASz9>&EHHOS)Ro!pYjfsX@Xfn=M-YFz?'
        b'bA(^cjRZ%{tM)@Pk^3opi&=DdsYn9ll=sa3o-k-CGwQ=g7=du3o!n}`<^ccf0Mx|{XU`8>?r*%!?mGLf_eRiJ-k|n_{-$S^S'
        b'kel`#Pbgtn4I7--}F3D6b8f>f}f7>eg*l^c^CnVIFh*_ih>d@LREoh2H79vZWiqKk!+K&V4(NaXhn6hw?wJ*DnsBovc^K`CG'
        b'ikaqF71?;&rGsGJCYiRZ`p-udHLlC4bl?cv|6x*$JQ92W|@u_Ev|)!hmduA!Y}ZCa$4VKr_SpfiqAMwJ<qUp@4q_uHnrB;tG'
        b'8kIS#CNl~3O^5Qf4-GKJ>asCKL<+%K-FnxFFG3@w^_{WBCjKI$uZX0i)eXY|rjGvV{9lI>gquj`@^7ksjZvEcl=wG!~8lCU='
        b'UME^3-hrRI3gCwrpNWKj|A}*`4qVWiJd5-yCPhGAuAFobaU18%rT1_S+sj6}p9|IL-JSJHcr*IHAj&a|-a{PIHp1@w=(_um='
        b'cV7F?@t;*&*}XUG}nA3<l6Vg@4Fgh531v>xILZjL4gh%T4!OQAyiLb&lTkZf7X*Isv9>9_0W9px8~jpy2F6i0VwcG`ZV~-@#'
        b'Eun-fkS7^8KFEcLcpFv#Ac@mqPqii<1dw`g47teBh&5KJ<1cj`QF2jn5O;fET@E)pN_gp&y1>F&1cdP`=%J@K+m8SH-wwaj)'
        b'ndqx>n2?EHNA?gK^c+@<dWzv9a2JwA{(9$!{bjnLAxECKSUXDPHz1l9yDM|*6FO`g+x&R36*@_f5l-+?^wF4c(Jb^M?v@R_S'
        b'lBjpS3a`ZiJ`*p2M*rlx5UI0Hb$J{hQKWE=e-y=7KdeZwLrhVs5%G2Ek7r;LLz8n3HX-M6T>fU`S-IRZf4PK=CU{3Wbb9%Rw'
        b'-k|SFxmRR<LY^a4?t=Lj5y_x?;-_*A*=IZYDI$KJn}Rg>r!v$E=>3)vPwh@$_K50^>h{Hy?}{w0pt{zKtIqM@?>P5X754p4p'
        b'3wKB9a0;pUN`1;q?W#iY@bSX1;1>W4yrq+8B$#!?^wtx&^LFtP~D{8uO|uq)VLD%QQfzqN007Lr7T;tllKk_)ve=a2H<C2EQ'
        b';0_M8J=Hb~6w0xf^7!!;ekgu1K_V>b(zCXQ|w{j=syR<SC`^fSx~isZQ`O2siI1'
    )
    stream = iter(unpack('<1249q', decompress(b85decode(table))))

    def read(*shape):
        if not shape:
            return next(stream)
        return [read(*shape[1:]) for _ in range(shape[0])]

    D = 1000000000000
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
                result.update(zip(*pair[:n]))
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
            sparse = [(i,j,t) for i,row in enumerate(T) for j,t in enumerate(row) if t]
            tested += len(X)*len(right[c])
            for v in right[c]:
                y = [0]*n
                for i,j,t in sparse:
                    if v[j]: y[i] += t*v[j]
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
