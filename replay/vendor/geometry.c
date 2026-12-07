/* Referee leaf bounds from Kirschenman §§4–5. Coordinates are in units
   of 1/scale and areas in 1/scale^2. The Python front end checks root coverage. */
#include <gmp.h>
#include <limits.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef long I;
typedef __int128 Wide;
typedef struct { I lo[7],hi[7]; } Box;
typedef struct { I a,b,o; int owner; } Line;      /* a X + b Y <= o */
typedef struct { I x,y,w; } Point;               /* w positive */
typedef struct { Point p; Line incoming; } Vertex;
typedef struct { Vertex v[24]; int size; } Poly;
typedef struct { Line u,v; I du,dv; } Hall;
typedef struct { mpq_t area,g[7]; } Face;
typedef struct { Face f[16]; mpq_t total; } Pieces;
enum Mode { UNION_ENCLOSURE, CENTRE, ARM_ENCLOSURE };

static I scale,cosine,sine,denom,fence;
static mpq_t limit,maximum;
static size_t worst,leaves,nodes,fat_pass,joint_pass;
static Box worst_box;

static void require(bool pass,const char *message) {
    if (!pass) { fprintf(stderr,"REJECT: %s\n",message); exit(1); }
}
static Line shift(Line l,I d) { l.o+=d; return l; }
static Line reverse(Line l) { return (Line){-l.a,-l.b,-l.o,l.owner}; }

static Point intersection(Line l,Line m) {
    I d=l.a*m.b-m.a*l.b;
    require(d!=0,"parallel crossing");
    I x=l.o*m.b-m.o*l.b, y=l.a*m.o-m.a*l.o;
    if (d<0) return (Point){-x,-y,-d};
    return (Point){x,y,d};
}
static int side(Point p,Line l) {
    Wide z=(Wide)l.a*p.x+(Wide)l.b*p.y-(Wide)l.o*p.w;
    return (z>0)-(z<0);
}
static void clip(const Poly *p,Line l,Poly *out) {
    out->size=0;
    if (!p->size) return;
    int a=side(p->v[p->size-1].p,l);
    for (int j=0;j<p->size;j++) {
        Vertex next=p->v[j];
        int b=side(next.p,l);
        if (a*b<0) out->v[out->size++]=(Vertex){intersection(next.incoming,l),
                                                   a<0 ? next.incoming : l};
        if (b<=0) {
            if (a>0 && b==0) next.incoming=l;
            out->v[out->size++]=next;
        }
        a=b;
    }
    if (out->size<3) out->size=0;
}
static Poly strip(void) {
    I m=fence*scale;
    Poly p={.v={{{-m,0,1},{-1,0,m,-1}},{{m,0,1},{0,-1,0,-1}},
                {{m,scale,1},{1,0,m,-1}},{{-m,scale,1},{0,1,scale,-1}}},.size=4};
    return p;
}
static void integer(mpz_t z,Wide n) {
    if (n>=LONG_MIN && n<=LONG_MAX) { mpz_set_si(z,(I)n); return; }
    unsigned __int128 mag=n<0 ? -n : n;
    mpz_import(z,1,1,sizeof(mag),0,0,&mag);
    if (n<0) mpz_neg(z,z);
}
static I uncertainty(Line l,const I r[7]) {
    int k=l.owner;
    if (k<0) return 0;
    return labs(l.b)*r[2*k]+(k ? labs(l.a)*r[2*k-1] : 0);
}
static void add_scaled(mpq_t sum,const mpq_t q,I k,mpq_t tmp) {
    mpq_set_si(tmp,k,1); mpq_mul(tmp,tmp,q); mpq_add(sum,sum,tmp);
}
static void measure(const Poly *p,const Line *supports,int count,const I r[7],Face *f) {
    if (!p->size) return;
    Point prev=p->v[p->size-1].p;
    mpq_t span,tmp;
    mpq_inits(span,tmp,NULL);
    for (int j=0;j<p->size;j++) {
        Point cur=p->v[j].p;
        Line l=p->v[j].incoming;
        Wide step=l.a ? (Wide)cur.y*prev.w-(Wide)prev.y*cur.w
                      : (Wide)prev.x*cur.w-(Wide)cur.x*prev.w;
        I normal=l.a ? l.a : l.b;
        integer(mpq_numref(span),normal<0 ? -step : step);
        mpz_set_si(mpq_denref(span),prev.w*cur.w*labs(normal));
        mpq_canonicalize(span);
        /* Boundary determinant equals o times this signed edge factor.
           A zero-area section can traverse a segment in both directions. */
        add_scaled(f->area,span,l.o,tmp);
        if (count) {
            for (int i=0;i<count;i++) {
                Line m=supports[i];
                if (m.a==l.a && m.b==l.b && m.o==l.o && uncertainty(m,r)<uncertainty(l,r)) l=m;
            }
            int k=l.owner;
            if (k>=0) {
                if (k) add_scaled(f->g[2*k-1],span,l.a,tmp);
                add_scaled(f->g[2*k],span,l.b,tmp);
            }
        }
        prev=cur;
    }
    mpq_div_2exp(f->area,f->area,1);
    require(mpq_sgn(f->area)>=0,"clockwise polygon");
    mpq_clears(span,tmp,NULL);
}
static void corridors(const Box *box,I r[7],Hall hall[4]) {
    I mid[7];
    for (int d=0;d<7;d++) {
        I width=box->hi[d]-box->lo[d];
        require(width%2==0,"unrepresentable centre");
        r[d]=width/2; mid[d]=box->lo[d]+r[d];
    }
    for (int k=0;k<4;k++) {
        I c=(k==1 || k==2) ? sine : cosine, s=(k==1 || k==2) ? cosine : sine;
        I sign=k%2 ? -1 : 1;
        I x=k ? mid[2*k-1] : 0,y=mid[2*k];
        Line u={sign*c,-sign*s,sign*(c*x-s*y),k};
        Line v={-sign*s,-sign*c,-sign*(s*x+c*y),k};
        hall[k]=(Hall){u,v,uncertainty(u,r),uncertainty(v,r)};
    }
}
static void decompose(const Hall hall[4],const I r[7],enum Mode mode,
                      int k,int mask,const Poly *p,Line support[12],Pieces *pieces) {
    if (!p->size) return;
    if (k==4) {
        measure(p,support,mode==CENTRE ? 12 : 0,r,&pieces->f[mask]);
        mpq_add(pieces->total,pieces->total,pieces->f[mask].area);
        return;
    }
    Hall h=hall[k];
    I du=mode==CENTRE ? 0 : h.du, dv=mode==CENTRE ? 0 : h.dv, unit=denom*scale;
    /* Both reflected axes point outward: u<=O, v<=P, excluding the inner
       u<O-unit AND v<P-unit. The first arm's inner cut shifts inward in
       the enlarged union, outward in the separately enlarged arm. */
    Line cut=shift(h.u,-unit+(mode==ARM_ENCLOSURE ? du : -du));
    Line top=shift(h.v,dv), far=shift(h.u,du);
    Line bottom=reverse(shift(h.v,-unit-dv)), near=reverse(shift(h.u,-unit-du));
    Line branches[2][2]={{cut,bottom},{far,near}};
    Poly common,tmp,child;
    clip(p,top,&common);
    if (!common.size) return;
    support[3*k]=top;
    for (int j=0;j<2;j++) {
        support[3*k+1]=branches[j][0]; support[3*k+2]=branches[j][1];
        clip(&common,branches[j][0],&tmp); clip(&tmp,branches[j][1],&child);
        decompose(hall,r,mode,k+1,2*mask+j,&child,support,pieces);
    }
}
static void evaluate(const Hall h[4],const I r[7],enum Mode mode,Pieces *pieces) {
    Line support[12]; Poly p=strip();
    mpq_set_ui(pieces->total,0,1);
    for (int i=0;i<16;i++) {
        mpq_set_ui(pieces->f[i].area,0,1);
        if (mode==CENTRE)
            for (int d=0;d<7;d++) mpq_set_ui(pieces->f[i].g[d],0,1);
    }
    decompose(h,r,mode,0,0,&p,support,pieces);
}
static void radius_term(mpq_t out,mpq_t g[7],const I r[7]) {
    mpq_t tmp;
    mpq_init(tmp); mpq_set_ui(out,0,1);
    for (int d=0;d<7;d++) {
        if (mpq_sgn(g[d])==0) continue;
        mpq_set_si(tmp,r[d],1); mpq_mul(tmp,tmp,g[d]); mpq_abs(tmp,tmp); mpq_add(out,out,tmp);
    }
    mpq_clear(tmp);
}
/* All possible tangent subsets are available. The suffix sums include
   only negative additive increments; the joint radius term is nonnegative. */
typedef struct {
    Pieces centre,outer;
    int order[16],count;
    mpq_t delta[16],suffix[17],gradient[7];
} Work;
static Work work;
static void subsets(int i,const mpq_t base,const I r[7],mpq_t best) {
    if (mpq_cmp(best,limit)<0) return;
    mpq_t tmp;
    mpq_init(tmp); mpq_add(tmp,base,work.suffix[i]);
    if (mpq_cmp(tmp,best)<0) {
        if (i==work.count) {
            radius_term(tmp,work.gradient,r); mpq_add(tmp,tmp,base);
            if (mpq_cmp(tmp,best)<0) mpq_set(best,tmp);
        } else {
            int j=work.order[i];
            Face *f=&work.centre.f[j];
            for (int d=0;d<7;d++) mpq_add(work.gradient[d],work.gradient[d],f->g[d]);
            mpq_add(tmp,base,work.delta[j]);
            subsets(i+1,tmp,r,best);
            for (int d=0;d<7;d++) mpq_sub(work.gradient[d],work.gradient[d],f->g[d]);
            subsets(i+1,base,r,best);
        }
    }
    mpq_clear(tmp);
}
static void bounds(const Box *box,mpq_t best) {
    I r[7]; Hall h[4];
    corridors(box,r,h); evaluate(h,r,UNION_ENCLOSURE,&work.outer); mpq_set(best,work.outer.total);
    if (mpq_cmp(best,limit)<0) { fat_pass++; return; }
    evaluate(h,r,CENTRE,&work.centre); evaluate(h,r,ARM_ENCLOSURE,&work.outer);
    require(mpq_cmp(best,work.centre.total)>=0,"union enclosure below centre");
    if (mpq_cmp(work.outer.total,best)<0) mpq_set(best,work.outer.total);
    work.count=0;
    for (int i=0;i<16;i++) {
        Face *f=&work.centre.f[i];
        require(mpq_cmp(f->area,work.outer.f[i].area)<=0,"arm enclosure below centre");
        if (mpq_sgn(f->area)==0) continue;
        mpq_ptr delta=work.delta[i];
        radius_term(delta,f->g,r); mpq_mul(delta,delta,delta);
        mpq_div(delta,delta,f->area); mpq_div_2exp(delta,delta,2);
        mpq_add(delta,delta,f->area); mpq_sub(delta,delta,work.outer.f[i].area);
        int j=work.count++;
        while (j && mpq_cmp(work.delta[work.order[j-1]],delta)>0) {
            work.order[j]=work.order[j-1]; --j;
        }
        work.order[j]=i;
    }
    mpq_set_ui(work.suffix[work.count],0,1);
    for (int j=work.count;j>0;j--) {
        mpq_ptr delta=work.delta[work.order[j-1]];
        mpq_set(work.suffix[j-1],work.suffix[j]);
        if (mpq_sgn(delta)<0) mpq_add(work.suffix[j-1],work.suffix[j-1],delta);
    }
    subsets(0,work.outer.total,r,best);
    require(mpq_cmp(best,work.centre.total)>=0,"joint bound below centre");
    if (mpq_cmp(best,limit)<0) joint_pass++;
}
static void physical(mpq_t q) {
    mpq_t unit;
    mpq_init(unit); mpq_set_si(unit,scale,1); mpq_div(q,q,unit); mpq_div(q,q,unit); mpq_clear(unit);
}
static void walk(Box *box,mpq_t upper) {
    int tag=getchar(); nodes++;
    require(tag>=0 && tag<=7,"missing child or invalid split");
    if (!tag) {
        leaves++; bounds(box,upper);
        if (leaves==1 || mpq_cmp(upper,maximum)>0) {
            mpq_set(maximum,upper); worst=leaves; worst_box=*box;
        }
        if (mpq_cmp(upper,limit)>=0) {
            physical(upper); gmp_printf("leaf %zu upper %Qd\n",leaves,upper);
            require(false,"leaf does not close");
        }
        if (leaves%250000==0) {printf("checked %zu leaves\n",leaves); fflush(stdout);}
        return;
    }
    int d=tag-1;
    I lo=box->lo[d],hi=box->hi[d],mid=lo+(hi-lo)/2;
    require(hi>lo && (hi-lo)%2==0,"bad bisection");
    box->hi[d]=mid; walk(box,upper); box->hi[d]=hi;
    box->lo[d]=mid; walk(box,upper); box->lo[d]=lo;
}
static void init_pieces(Pieces *p) {
    mpq_init(p->total);
    for (int i=0;i<16;i++) {
        mpq_init(p->f[i].area);
        for (int d=0;d<7;d++) mpq_init(p->f[i].g[d]);
    }
}
int main(void) {
    size_t declared;
    Box box; mpq_t upper;
    mpq_inits(limit,maximum,upper,NULL);
    require(gmp_scanf("%Qd %ld %ld %ld %ld %ld %zu",limit,&scale,&cosine,&sine,&denom,
                      &fence,&declared)==7,"header");
    const I cap=1L<<32;
    require(scale>0 && scale<=cap && fence>0 && fence<=cap/scale,"grid range");
    require(0<sine && sine<=cosine && cosine<=denom && denom<=2048,"normal range");
    require(cosine*cosine+sine*sine==denom*denom,"unit normals");
    for (int d=0;d<7;d++) {
        require(scanf("%ld %ld",&box.lo[d],&box.hi[d])==2,"box header");
        require(box.lo[d]>=-cap && box.lo[d]<box.hi[d] && box.hi[d]<=cap,"endpoint range");
    }
    require(getchar()=='\n',"header terminator");
    mpq_set_si(upper,scale,1); mpq_mul(limit,limit,upper); mpq_mul(limit,limit,upper);
    init_pieces(&work.centre); init_pieces(&work.outer);
    for (int i=0;i<16;i++) mpq_init(work.delta[i]);
    for (int i=0;i<17;i++) mpq_init(work.suffix[i]);
    for (int d=0;d<7;d++) mpq_init(work.gradient[d]);
    walk(&box,upper);
    require(getchar()==EOF && !ferror(stdin) && leaves==declared,"incomplete partition");
    physical(maximum);
    printf("ACCEPT nodes=%zu leaves=%zu fat=%zu joint_or_arm=%zu\n",nodes,leaves,fat_pass,joint_pass);
    gmp_printf("maximum=%Qd leaf_one_based=%zu\n",maximum,worst);
    printf("worst_box_grid=%ld",scale);
    for (int d=0;d<7;d++) printf(" [%ld,%ld]",worst_box.lo[d],worst_box.hi[d]);
    puts("");
    return 0;
}
