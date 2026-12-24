def verify_upper(p=2743, q=5000):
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
        b'c-rk*Sv;2A+Fy@(Dw*CwWk`sODWZ@JDT+jfD5Zo_5t$pvtITA`5Rp(MNr?z45owSVg(75(&_K`r-}~f!PTKoB{0_F0>$lc5{'
        b'I6-Pb={Agyv<77+gQk+qcT^w_^^^2*MEuiEoLJHx0Ni~@>ofK>NNMKbIjyVf2yxOINj<ZM7G}b^$}}A9G3Vl&|)X#t6(!NUV'
        b'uh!l*H7y84+?&W0A~uCPG>lDW!)>(n$21Lz|;G3HhNJs7~2g7&s%__=}KnH}(MIg@i=i+tP7`m5>Ursz-5cgwRf=v34&5o^H'
        b'^%Ge03!${n)N9|(EAeUiDrh7iTt64pB`gv?Ay3pR7ph#kw)mFM*dN&A%EZ$={|P~umDhA@r%d^l<6$xVo6Z+3Vxa5>hN8G8R'
        b'9#5lU!pbofh13uA#z%6ALk(Jk_k?#+(SnACP;i=1g_Ie2+u?NQI)4vennay#N)ryeq#`^U-h|5UdJjjTZMmEfgY<1KoWY*hC'
        b'GYPmQob2aK7tqM$Wu_M$z-1D<I%|skd$rO>pG_0;)Y<1@#v(#`N{0BffcrSHrBB75Mmmn`dNZ9Sg!x)#%13d~$LDPQg=j=7C'
        b'otxq1tDLe4)QC(j;idJf|xl%)T$chwyr`x7L+FyBCg9kPpcK!;7{Az>Bf141V7H+^$PMsCQ^KXUy;u#tt)~egk;7?zwboe6w'
        b'^u{OP!#Rqi$16YYPZT=IGkUFG0x1^A!@#Ry3k=K4qT#4njs<M8!j3|9SDPXcjslBZg~xEoBMGW9R*MKa_I|x(*=^D#2D78Hm'
        b'R-Tq>;v`MD(NC_6Sri0N|vw8Nr=gnm7C(-XKA?^<Mb3=$%fC4O8VdHA(t=JtKoKeijWTXrj&tRZB1q@w6gc|vSH#b@n>{Bh+'
        b'+o77gL50%VZoh1p`+SPh=2JtEx`P0312zmFk*NTgW5YD(yPM@&f?|!eW3j17|Zn6XD*B>D~n=hfwLnMUd+13)`eK&*42z{m_'
        b'c%yY@0U?!|;bX_t&_{PX_$Cxk@8R|ld*HhJ_PXv<B!n#^A=L+Y=yP=3E)73DbgjL&X%SLaJutHkbzgmVvDX&l!K0=*oK2Syu'
        b'K=E!_rQHKVds|w+~@Zl3aYlCADBcp{#GW$`qRO-Jmg9BaF$^y<U{tcFRK6!xgoY*8@QVUf62(NBgEM>E<XtU;kS9%Y!-19tN'
        b'q=Qg1FvXYhcacAS7s)N+osf*f+o7D8hbZ(OYQ^?8lxzGY|&cnhrO=7s%()!xkc3u-EUEWEYOQFI~JYE5eeH`)!}5+SkMHE0t'
        b'EIu%qpwP9MX$+N!WdD_Mw;hr+BhNz`#)!x{GDo6y(IDfuz*&rBm|Ru=N}3^VnWaURq&7L4}+x8|&xsUL9Lo%KU6A&))oaZ0k'
        b't8`mKjZY!+gtE&}jcM;-$KgZew_ILvPQ;lH1OuU6FYd8G%Vlqpe55A~WrWoubyRdMWZze?l#j{RLtP59jtB)cN)roUj>WF9D'
        b'%xSSb?it-V<y)@cOL07WmJELqzE<^BBmX>4{`z;_|M&O5zyHsFjr;U!bAQw6f8v`Og|)SSe@AD@%8he>mOJ+S%<3l47WdexE'
        b'QWm(?<-5$>2x}8g-wzk&h5#o&Rkjaf9#meWIFVLPA6K{%He$Z?N@!t4?N*d#rG1iFF1Zf(-!if3gcFqvvm5(rRhzlurGb;<G'
        b'Ho8e{fFJx;@y2^)1tP275ry6f9bK3VQFO_eOaApwpY`chg=`@5WNA?fne+T8i<*`?0UyI$=5vz2{~8Kk!_Ts^lAfnV_GaH+k'
        b's)q|<l#Ei&YUUn-+x19rGKlAm6iILZ*GBiqa9cc8*63J*&n&i5k8VgXnusQ>t!jlAWGr^+(pzHVPTF`&nQZ_Kx2?>O#}#5>j'
        b'J-oOtJ&i1$j>^H@aS_i=&-zzL0xQ592DrxCb#Lpzt{r7g@dyT~gjWggMI92U)8n`r`gv3i!e!BHpM?h6R{5+P!M#$;?I!Vj$'
        b'-b4j@^;a|K@mqa7@B;7G(ydeRI`EHc$eZ5;xNW@_dUwG8;S-h;4u8w;rnC4V{<^Dmr@w%DZcCONWw0aUte_eNz0Q6=jZpZ(K'
        b'YNq;2kpQ2-^$mO{ha@y|0c8xwo8K_7#P(Y|Lf0kue>zbPJ*VnXSpyj;AV+?k4(V-IC}Z2hw!W2YO#Mm10GH9S|JPM=QgC>Zw'
        b'CKutp1A>@Rz%Ve2)R&HqrmmBT#v_iy?baNA;Iaf>I&h(06+#fdPNZG4mEB=s&vBb_L@pVZGUQh!>QFEq)y}_o?fusLn^7^_a'
        b'%E^BC&Crj2Ij!-exxHCIxP{7ZIMTnYhynMLwpYTinZc5ZW_`kOg>=XuyOrQOS5#=9cyvNt1uAx@dRZ~lw1f9vzol84w2SQnJ'
        b'sPR$Fk>I+_DpKG=Cfe6%@_v^9)ZVY-KgRAqm;N4Ts{>m$eQOjy)k&iayzcHWjvW6TxdqiC(m6z9Z*8S9+$5cTNM*oQx<eA)O'
        b'uwyG(FkB8fE+NhG0Pw>+UVY@lTE?fSlpAv*JO9p|(|m+{_sQ4&z@R4(C324s^U$5vaOcxFcqe0XGaZ3Hq4mzq9r|V23O?Uq&'
        b'qO=iejGID=g`X$)Mx9FTP2Sf?0Adknngi=wJNvCQONZz`w{k#<-hkI|KrFfuJk|m)l8OdX$|-XOh-Mk|3m+2gf}jE0l$_w4)'
        b'$JRu=gppKF1M$G(FzY@fQ9XPPu%KXJXJh8QaZ+{y0&2qMRS}zT(iqUC=iZ;z`0-MMPJ;=BDnM-5!b?j)ULPs-zHy`^bd-vS$'
        b'c`o%`|uf)21>clT7%S?t@jb`4a*&KsQ@=SDD(=uW1+VFk6%;vG_B$jjArAGIgYe}kuca%0dRTFm1YZczDOl<i;%{h0Lv2YO-'
        b'mRLzL=Pw4mAZOaY7zVYq!v=jz>ljCcu;-GhQXZ~wT?0Z>g3pj)Njl?8W0k1%(z<o9BAIKr+v)CB=hSoWM7W>Uw`Rnurkgp8m'
        b'j&)d<CYXx#BA=>_$4}M5PNwXb!3fSrEtAz>cEGWgxZn}RfIsBpY8C?=U0<aTS@`)OqAffde7Rnc=Tn#u{SL?s$HVSNYxyxp4'
        b'hFyZxKoS-F>hz_t`@;u9I1BAtOz(x24!#X*+PPz?BF?%bL)`Hs?Co+e!8c!ryl!ztFlI18Rk0+<LM&>)Vvzlq|5{R7Y8!*MA'
        b'-j(|DAc=_OyiQ&wPtjBg@Q@Z|-M)n|96qx&O2)zjgUTuBs$u&2|R4@*K;{qqz6eHY_asioQ8N^{h340WZY%?6@=ZI8KR3^uS'
        b'-$W4|lwskqpt{%vngDl%>wb*OmQxH=MbJH>N*Bz1;Pe>l5Kf{WpMN~FVfAt&t4t&;CDfd1V*ZJPG*W1sJ_uA6`1Jv5lI--Nu'
        b'q@-+I@#o+gXwPmSCsP|0%cJ*`AC$%ewHxlc&=9|+jAwS<Rb2uF9_`~*jdr_B_=6dE#@TWB@JGzV^4oUGfeOACNzAVL_gtdb^'
        b'N!kOxVX{i$PV|+n_uLLS#Ai4o%<`T=ZzVZi8^lH3Go>q7QQt7<N567$PpJ+LjZp8x7Oj9lFUSjS<`PRq9!tb#Ur_bxUcajC7'
        b'=xW9dm@~ek)Mu(T5|QEJ0-nD*C0Q^uHS5nmJ+f<_;B6|tQF!cy)_y7LQ(sAHw*6H1)E*j{BaL1PiQpw0({F{UB%Cc=ivU)`4'
        b'1r9vuT6Z62#x}Q}bp4`s+|DH;XRAIp%0Q%XS60Pv&I$Zi64uB3&8G@qeEKKb5>Rq<y8+*;>biM!(VNpIsLi3^LqfVSYxhs4w'
        b'vVqg&^!(MR`mbhU?n{=?7LFj_~w<4?t-L$yIg!Va}AL4LjkH_VM<{pA+zt{>JL0&ND88SF}Y<Z^!kzn5JMOte713~QP!n!>z'
        b'h@P4$24f$6%s%A8d_(eA=<#_^cgWYDycaVFYm9Ni2)z`4`(=678oW}K%uv2~KjGHj@Qb+cO76YeZ^2Xt-h)d(a?%v1fFWu{P'
        b'VGRuUk0iy@rJ$$4{$O_)>O0lnxv>}aOxC<Uvk>-Eb>!MN;N34tuh=6+%~iCbd1a_W=y0l-Eb{NyDZt$ce=9%mo}%8xmga9lj'
        b'qvwkcQkJ)H8*Swn7>SfkjFc7KUFTqcWPp8x8jd~@E6a@$xWj_)Z`3KD2Wkrt}foh8U3iYDaeE$cJ3(s)VD?A<?g<fVZ}Yf9d'
        b'WE%6@3(V_+8y`)R*H~LZk-l%=tMxzM<kb-cxrQ)b)!jJr@2Sc~H@~8GSwZ_xt<?oP(W8^z^L^_g2tV&X0CDpAO9jS%0GMeB~'
        b'Pxb^u>hw2(Zf@_to=!xH@|RdHNG8+ch4e{C#Aejhin#Q9<!U{U+wC;S=WE55%B>$g3TqaL76k@QY`&{O)o!W7OekNDN!VQ*g'
        b'7?7eM>qhTy_T|VB^Rq9=G4!BP;s*jI+okX1mKl7D*r_-fu?w)-Dz0eEAkCMP|H<o)Oi@Lm@+W0$<n#X<T%5S1B-#2D%xsSYm'
        b'?#$tQjCgBA!h%%5PyD!Hh`Rr+m)nj}?^N!ln0z|qXpfw=IDtPppY2@}@Pm0CoUcNE^oDc?y2HPU8w;G9r|5J`Gu2V*cdfNgJ'
        b'<fI`pVq=cKf<wpNw2KL0&>CC!}lA}M*{~rC$p*V7kTq}ny_DL?3S|xelD!o@7x9b^7@te^N<J5PA~TgYR;2=@iiX#(s1FtEd'
        b';sBWt&=bQID9MB)2r2|G@RWA!X<fd+rUUozM@qIPo%+no|U``M1FD-^E_z)V;gCb6{%(;#$94wD1G`2>G^b+zI<_H%^DoAYZ'
        b'OEC#awQh^TRNmEH)Q{%hXg86)t!Ewrvt?{Y7TiB|&Re?6Yn^-2iynQ3kC7WC&UQ~MZg^h^BSdz-0upxbQf#ZAc9>GkRGB91N'
        b'eZ!2uU7ty%BhkEDNstM}7Kpfub=`XiH-bEshc8i)D!*&Q*1ApzrE7>)`iMd+0T?P17MGk3`6#iu0v;*|)0^@GZ;r+F#5EI{l'
        b'{*)HdFWQGb%qXtWivpfqcBHQ{`p>{rdRHg*JD;aUHi0$@Ju5!TO3l5ib~qtlu33`Dtf}9xl+Rr~3O~vd8%(J=^JwY9d1J^=_'
        b'u7ca1mN{7-@B~?RBoY7V;yKX+tK+1{>Z;`cDX>kW2eiasC(v$_uanZSgSwzDZ~bQ3YWPR)Up5kiiVFg@FF_ydMd(h+u_qXUZ'
        b'}h5xWvg_kTaGxJ(LT3TImbaJE`xE(4h7<P_L0g#s1LC&AzW92fIhQ%NJ$>za-m4in>4YzJB7S@_8V^TID19OhcIzQ+;)HwDW'
        b'ra`bM&Na{UnU=wx5c?~C)H8aHjv54)VSIZJO)4NdntJH)%FTECK-i<YS#cvgk;Q6>ALyZJMno@zaMwgQPL|6C(|4t(GJUAY^'
        b'9|3UQhYHxfX@g`}0qx##j_lw|l=yAD6ALs{ul+3K#TCB@C2A*w)eZh+3X@k(Wy&0*I2R=_2t4R<1a^GvHRs?&Z!@2W*Q{O+U'
        b'%d@p`@3RE6Zgs&!!gPGw3TEK^UidIzCG=<ZKUg${e7aoObG`<0G*R)e`Ji*mR<@Fe=fcLx>fcm7b}apS6V9JQz~vcn<afPU;'
        b'O>6-vnYo%<p9p%`#BeJR;(+{4{H?xH~xg@Hyx~*j^s!mKwh6L&7jK;(CG<mEsC=^=l%MPDnit~pE(&G3%{GUPNcPBT^r@2E&'
        b'%+|-TD#1cqazs)7zH8&w}MLI(+Cujl-5l;!tPvRmw}1a1Os*Ut!h?zk&{3l~+dJjfrfFhyebP5}{V=9DKRGM1K<T4Yg-Yyh2'
        b'`dtatflQTLX`{giy*tQOutsPFX!acUMkuxp(`!ltP21Lg|`k>F383sogTFGX5;a2xK$6-joJbJSeE%}XQ${(k+y_gxP0iA&G'
        b'91VZoTQ=#p)@MFt1eTnao3l^}fXvDrJb5YwW)IIbyuf$H^8@4goOJe_Bz16FI$n%rYK?xh!5xDL?8#;}9c5%pxv*7<+d##ZL'
        b'c|2jW*l`lH*=Cd5RrKBV2Z=Lzz%jn`;9UdO;l?3qrSLbo!D?Rt^}Efvqs*F!OEvV<3hMXRp#_(Q<l(<l>>U?T#8Z<x*7y{7d'
        b'J28c$-voZ-+t=^;(2JV5U>M$z8@F2EP~yF(>-<dus7tLK9+%b#QDbE-wjybzEiemJ^cO<{&spk<oCZAbffMOWhqfsYtZGl+%'
        b'm<1U)?rwc>?h&53YHcjyl;UH;;Cr|Dqi(cG!S&HkjE5!9VSqpqI~aUoJ0S+q@k6Mm@^H;^TBWf8mDDRQ`^XGMTJGpIEhy%jd'
        b'wa!eQ;PZ}7)lQb3IQ{$_57>c|A&W244}LGW7|h7W6CE!<Y<UW~kLlztgP{f-l_zN%0a{7xC0GY7H1PD}ks1N;?cdUcM%+kD2'
        b'6MQ@l+cX%e-%MUqqf#ri<)c5Usn>7UTGgtC{7h_*(ds{09{Eb~xU9LDs{Z617<c56wDDkPG-bsZ}(J((yb_4sBg`ky%8uR4w'
        b'Ks4{|(W*fIXSlr`_C}p=Mrf;5L;tG%!{}JN50>|OhCKoIvW!E@2KKHmD%A=^U*>0q+4~~zrxzzm55XT7cf}_rsDIO<f)`2fK'
        b'VM3<zXJQVPgI7e-z|P?ReZNcUe%%$x4wp+Pv%QAbNEqvQ^ThT_lvQ)Zq{S06CHg!tAMAZ8<FXVd}Z0L87_x@*WL$@OQ`Q6R$'
        b'-@5YX0@BGg*cG)@w?IUZAoa;Y-$m=J>wWt_A**w`MzcQ}_IUarsH$$+3K#%0yhIt+!LD-v@hUTjIW<t`Rfy>7Jk!CkL`u0I%'
        b'IP;av~-FYYmKU59=QTeSPNJM{NibvnPrc~5bDvzrBLhf`$&72w}HJNR}N{E~B1JERKxgY)@zyaC^-KG<X){Ft7%q2wp%x7LH'
        b'_ssF?M#Wbi!y*Ec%e|J%SaW)toyam4_{BqxOqc1n<-dz`p{RjK%2X7<K#@h1*9>K1LBkvH#G1BMR^ji`9lD||~Z-X`&m}~3;'
        b'6;snp35P#kHnV*bu<w~wZbsd=mz{RjQtLpKg$_@V-wLT!>-<4WhA!&IfO>zGvNC~vBb8lI1E9=}Sz=1CcV)w&qIOWe=@kcy;'
        b'Kv^G-ZC@f$M5eOyQ|=*_vaWHDxU?SZ%mxgH+=r>8lTbsxf+@qf5EOy^HHY>oHt{|B!40J)$;MCH4pmKKTfZq9Q=O)%Dlr('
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
    for a,b,c in product(letters, repeat=3):
        # Individual factors may be signed. Products in both orientations
        # must be nonnegative. Column 12 is already in the common tail.
        for result, front, back, weights, outer in (
            (right[a],P[a,b],P[b,c],N[0][a],N[0][c]),
            (left[c],A[b,c],A[a,b],N[1][c],N[1][a])):

            pair = mul(front,back)
            check(all(min(row[:13])>=0 for row in pair), 'product')
            for i,t in enumerate(weights,1):
                check(all(1000*pair[i][j]>=t*pair[i-1][j] for j in range(13)), 'cone')
            result.update(zip(*mul(pair[:n],rays(outer))))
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
