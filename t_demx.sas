*---------------------------------------------------------------------*
| PROGRAM: t_demx.sas
|
| PREVIOUS PROGRAM: d_adsl.sas
|
| NEXT PROGRAM:
|
| INCLUDE FILES: None
|
| INPUT DATA: ADSL
|
| OUTPUT DATA:
|
| FOR USE WITH: SUN under UNIX SAS 9
|
*--------------------------------------------------------------------*;
options ls=170 ps=45 orientation=landscape nocenter nodate nonumber topmargin=.65in leftmargin=.65in bottommargin=.65in;

options orientation=landscape
        mprint
        nodate
        noquotelenmax
        source;


proc format;
          picture percx_sppct (round)
                . = '-'         (noedit)
                0 = '(0.0%)'    (noedit)
         0<-.499 = '(<.1%)'    (noedit)
         .5-high = ' 009.9%)'  (prefix='(')
      ;
          picture dash2space
                low-high = ' ';

   value NY 0='No' 1='Yes' 9= 'Not Applicable' ;

    value bmigrp
        1="Below normal (<18.5 kg/m ^2)"
        2="Normal (18.5 - 24.9 kg/m ^2)"
        3="Obese (35 - 39.9 kg/m ^2)"
        4="Extremely Obese (>=40 kg/m ^2)";

  run;

/*******************************************************/
/*** standard SSR formats and special ODS characters ***/
/*******************************************************/

%inc "/trials/reporting/App/macro/ods_special_chars.sas";
%inc "/trials/reporting/App/SSR/ssr_formats_v3.inc.sas";


/***********************************/
/*** color scheme for ODS output ***/
/***********************************/
%ods_color_scheme;

/**********************/
/*** ods formatting ***/
/**********************/
ods escapechar='\';
%let footstyle=%str(\S={just=left font_size=8pt font_weight=light});


%let tfile= DEMX;
%let progname=t_demx;

options orientation=landscape;
options printerpath=postscript;

%ods_template_utf8
      (tname=cpn5001_tables,
       docfontsize=8pt,
       docfontstyle=normal,
       titlfontsize=9pt,
       titlfontstyle=bold,
       headfontsize=8pt,
       headfontstyle=normal
       );

*ods pdf notoc file="../tables/t_demx.pdf" style=cpn5001_tables bookmarklist=hide;
ods rtf file="../tables/t_demx.rtf" style=cpn5001_tables;
ods listing close;
%sourcefoot;

%rprog_data_asof_date(master_file=adata.adsl);
%put &asofdate.;

data adsl
     adslv6f (where=(V6FL='Y'))
     adslv7f (where=(V7FL='Y'))
     adslusa (where=(REGION='United States'))
     adslafr (where=(REGION='Africa'))
     adslmex (where=(REGION='Mexico & South America'));
set adata.adsl;
where cohort = "ORIGINAL";
if CORTFL = "Y" then CORTFLN = 1 ;else CORTFLN = 0;
if DEXAMFL = "Y" then DEXAMFLN = 1;else DEXAMFLN = 0;
if PREGFL = "Y" then PREGFLN = 1; else PREGFLN = 0;
if sexn = 1 then PREGFLN = 9;
attrib
CORTFLN label = "Corticosteroids for systemic use"
DEXAMFLN label = "Dexamethasone conmed"
PREGFLN label = "Positive Pregnancy Test"
;

tot=1;
run;

proc contents noprint data=adsl out=pc_adsl (keep=name label); run;

%macro statz (ordr=, var=);
 proc summary data=&ds ;
        var &var.;
        class ENRGR1N;
        output out=&var.stats n=n mean=mean std=std median=med q1=p25 q3=p75 min=min max=max;
    run;

    data &var.statx (keep=ENRGR1N grpord vname ordr value col);
       set &var.stats;
       attrib col length=$20;
       attrib value length=$200;

       if missing(ENRGR1N) then enrgr1n=99;

       grpord=&ordr;
       vname="%upcase(&var)";
       ordr=1;
       value="N";
       col=strip(put(n,best.));
       output;
       ordr=2;
       value="Mean (SD)";
       col=put(mean,4.1)||" (" ||put(std,5.2)||")";
       output;
       ordr=3;
       value="Medium (25th, 75th %ile)";
       col=put(med,4.1)||" (" ||put(p25,4.1)||", "||put(p75,4.1)||")";
       output;
       ordr=4;
       value="Min - Max";
       col=put(min,4.1)||" - " ||put(max,4.1);
       output;
    run;

    proc sort; by grpord vname ordr ENRGR1N; run;

    data &var._stats (drop=enrgr1n);
        merge &var.statx (where=(enrgr1n=1) rename=(col=col1))
              &var.statx (where=(enrgr1n=2) rename=(col=col2))
              &var.statx (where=(enrgr1n=3) rename=(col=col3))
              &var.statx (where=(enrgr1n=99) rename=(col=col99));
        by grpord vname ordr;
    run;
%mend;

%macro sstmt (ordr=, ovar=, var=, f=);
     %if %length(&f)=0 %then %do;
            select distinct &ordr as grpord, "%upcase(&var)" as vname, &ovar. as ordr, &var. as value, sum(case when ENRGR1N=1 then 1 else 0 end) as gr1,
                   sum(case when ENRGR1N=2 then 1 else 0 end) as gr2,
                   sum(case when ENRGR1N=3 then 1 else 0 end) as gr3,
                   sum(tot) as gr99 from &ds. group by &var.
            %end;
      %else %do;
            select distinct &ordr as grpord, "%upcase(&var)" as vname, &ovar. as ordr,          put(&var., %str(&f)) as value, sum(case when ENRGR1N=1 then 1 else 0 end) as gr1,
                   sum(case when ENRGR1N=2 then 1 else 0 end) as gr2,
                   sum(case when ENRGR1N=3 then 1 else 0 end) as gr3,
                   sum(tot) as gr99 from &ds. group by &var.
             %end;
%mend sstmt;

%macro eachrpt(ds=);
%statz (ordr=4, var=AGE);
%statz (ordr=8, var=BMIBL);
%statz (ordr=10, var=COVSTDY);

proc sql noprint;
    create table oatot as
        select sum(case when ENRGR1N=1 then 1 else 0 end) as gr1tot,
        sum(case when ENRGR1N=2 then 1 else 0 end) as gr2tot,
        sum(case when ENRGR1N=3 then 1 else 0 end) as gr3tot,
        sum(tot) as gr99tot
        from &ds.;

    create table demcat as
        %sstmt (ordr=9, ovar=BMIGR1N, var=BMIGR1) union
        %sstmt (ordr=1, ovar=., var=region) union
        %sstmt (ordr=2, ovar=., var=country) union
        %sstmt (ordr=3, ovar=., var=sex) union
        %sstmt (ordr=5, ovar=., var=AGEGR5) union
        %sstmt (ordr=6, ovar=., var=race) union
        %sstmt (ordr=7, ovar=., var=ethnic) union

        %sstmt(ordr=11, ovar=., var=SMOKENOW, f=NY.) union
        %sstmt(ordr=12, ovar=., var=SMOKEVER, f=NY.) union
        %sstmt(ordr=13, ovar=., var=MHANY, f=NY.) union
        %sstmt(ordr=14, ovar=., var=MHCEA, f=NY.) union
        %sstmt(ordr=15, ovar=., var=MHCHF, f=NY.) union
        %sstmt(ordr=16, ovar=., var=MHCKD, f=NY.) union
        %sstmt(ordr=17, ovar=., var=MHDIAB, f=NY.) union
        %sstmt(ordr=18, ovar=., var=MHDIABDX, f=NY.) union
        %sstmt(ordr=19, ovar=., var=MHHIV, f=NY.) union
        %sstmt(ordr=20, ovar=., var=MHHYPER, f=NY.) union
        %sstmt(ordr=21, ovar=., var=MHISD, f=NY.) union
        %sstmt(ordr=22, ovar=., var=CORTFLN, f=NY.) union
        %sstmt(ordr=23, ovar=., var=DEXAMFLN, f=NY.) union
        %sstmt(ordr=24, ovar=., var=PREGFLN, f=NY.)

        order by grpord, ordr, value;

        create table demcatx as
            select a.*, b.label
            from demcat as a left join pc_adsl as b on a.vname=b.name
            order by a.grpord, a.ordr, a.value;
        quit;

  data dem_summ;
      if _n_=1 then set oatot;
      set demcatx;

      if missing(value) then value="(not reported)";
      if vname="AGEGR5" then label="Age Group";

      array g {4} gr1 gr2 gr3 gr99;
      array gt {4} gr1tot gr2tot gr3tot gr99tot;
      array p {4} pct1 pct2 pct3 pct99;
      array c {4} $50 col1 col2 col3 col99;
      do i=1 to 4;
          if missing(g{i}) then g{i}=0;
          p{i}=round((g{i}/gt{i})*100,.1);
          c{i}=put(g{i},4.)||" ("||put(p{i},5.1)||"%)";
          end;

  run;
  data dem_combo;
      set dem_summ age_stats (in=nage) BMIBL_stats (in=nbmi) COVSTDY_stats (in=ncov);

      if nage then label="Age";
      if nbmi then label="Baseline BMI (kg/m\{super 2})";
      if ncov then label="Days from First Symptom/+ Test to Enrollment";
  run;

  proc sort; by grpord ordr value; run;

  data dem_tbl;
      set dem_combo;
      by grpord ordr value;

      lineno=_n_;

      retain ord;
      ord+1;
      if first.grpord then ord=1;

      if label="Baseline BMI (kg/m^2) WHO" then label="Baseline BMI (kg/m\{super 2}) WHO";
      value=tranwrd(value, "^2", "\{super 2}");

      if value="Severe Overweight/Obesity 30 to 34.9 kg/" then value="Severe Overweight/Obesity 30 to 34.9 kg/m\{super 2}";
  run;

  proc report data=dem_tbl nowd split='|' contents='' missing
   style(header)=[background=&headcolor just=l]
;
col
   lineno grpord ord label value col1 col2 col3 col99;
   define lineno / order order=data noprint;
   compute lineno;
    if mod(lineno,2) = 0 then do;
        call define (_row_, "style",
                   "style = {background=&rowcolor}");
     end;
     endcomp;
   define grpord / order order=data noprint;
   define label /  display left "Characteristic";
   compute label;
    if ord ne 1 then do;
        label=" ";
     end;
     endcomp;
   define ord / order order=data noprint;
   compute ord;
      if ord=1 and grpord ne 1 and mod(lineno,2) ne 0 then do;
        call define(_row_,"style","style=[bordertopcolor=black]");
        end;
      if ord=1 and grpord ne 1 and mod(lineno,2) = 0 then do;
        call define(_row_,"style","style=[background=&rowcolor bordertopcolor=black]");
        end;
    endcomp;
   define value / display " ";
   define col1 / display left "Group 1 -|asymptomatic"  style(column)=[cellwidth=1.5in];
   define col2 / display left "Group 2 - mild symptoms,|not hospitalized" style(column)=[cellwidth=1.5in];
   define col3 / display left "Group 3 -|hospitalized" style(column)=[cellwidth=1.5in];
   define col99 / display left "Total" style(column)=[cellwidth=1.5in];
   run;
%mend;

title1 "CoVPN 5001: A prospective study of acute immune responses to SARS-CoV-2 infection";
title2 "Interim data as of &asofdate.";

title4 "Table 1. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants";
%eachrpt(ds=adsl);

title4 "Table 2. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants with a Visit 6 (Day 28 clinic visit)";
%eachrpt(ds=adslv6f);

title4 "Table 3. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants with a Visit 7 (Month 2 health contact)";
%eachrpt(ds=adslv7f);

title4 "Table 4. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants - United States";
%eachrpt(ds=adslusa);

title4 "Table 5. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants - Africa";
%eachrpt(ds=adslafr);

title4 "Table 6. Baseline participant characteristics by COVID-19 severity at enrollment, among enrolled participants - Mexico & South America";
%eachrpt(ds=adslmex);

ods rtf close;
ods listing;
