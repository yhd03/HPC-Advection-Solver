#include <stdio.h>
#include <math.h>
#include <stdlib.h> 
#include <time.h>

// Définition de la structure pour les fonctions
typedef double (*FuncPtr)(double, double,int);

// Définition de le structure pour stocker les paramètres
typedef struct {
    int nx, ny , nt;
    double xmin, xmax, ymin, ymax,dx,dy;
    double tf,dt;
    FuncPtr vx; 
    FuncPtr vy; 
} Schema;

double v_x(double x, double y, int cas);
double v_y(double x, double y, int cas);
double max(double x_start, double x_end, double y_start, double y_end, FuncPtr func, int cas);



// Définition des vitesses pour les différents cas tests
double v_x(double x, double y, int cas){
    double res; 
    if (cas == 1) {
        res = 1;
    }
    else if (cas == 2) {
        res = 0.5;
    }
    else if (cas == 3) {
        res = -y;
    }
    return res;
}

double v_y(double x, double y, int cas){
    double res; 
    if (cas == 1) {
        res = 0;
    }
    else if (cas == 2) {
        res = 0.5;
    }
    else if (cas == 3) {
        res = x;
    }
    return res;
}




// Fonction max pour calculer le pas de temps à partir de la CFL
double max(double x_start, double x_end, double y_start, double y_end, FuncPtr func, int cas) {
    double max_value = func(x_start, y_start,cas);
    double max_x = x_start, max_y = y_start;
    double x, y;
    double step = 0.01;

    for (x = x_start; x <= x_end; x += step) {
        for (y = y_start; y <= y_end; y += step) {
            double current_value = func(x, y,cas);
            if (current_value > max_value) {
                max_value = current_value;
                max_x = x;
                max_y = y;
            }
        }
    }
    return max_value;
}

// Initialisation du schéma 
void initialize_schema(Schema* s, int nx, int ny, double xmin, double xmax, double ymin, double ymax, double tf,int cas) {
    s->nx = nx;
    s->ny = ny;
    s->xmin = xmin;
    s->xmax = xmax;
    s->ymin = ymin;
    s->ymax = ymax;
    s->tf = tf; 
    s->vx = v_x;
    s->vy = v_y;
    s->dx = (s->xmax-s->xmin)/s->nx;
    s->dy = (s->ymax-s->ymin)/s->ny;
    // s->dt = 0.9*s->dx*s->dy/(s->dy*max(s->xmin,s->xmax,s->ymin,s->ymax,v_x,cas)+s->dx*max(s->xmin,s->xmax,s->ymin,s->ymax,v_y,cas));
    // s->dt = 0.01;    
    s->dt = pow(s->dx,1);  

    s->nt = floor(s->tf/s->dt);
}
    

// Fonction pour calculer le produit matrice vecteur pour les différents schémas 
void produit_mv(double *u, double *res, Schema schema, int s, int cas) {
    int nx = schema.nx; 
    int ny = schema.ny;
    double dx = (schema.xmax - schema.xmin)/nx; 
    double dy = (schema.ymax - schema.ymin)/ny ; 
    double dt = schema.dt;
    double xi, yj; 
    // Schéma explicite décentré (à gauche ou à droite)
    if (s==0) {
        double *coef = (double *)malloc(5*sizeof(double));
        for (int j=1; j<=ny; ++j) {
            for (int i=1; i<=nx; ++i) {
                int I = (j-1)*nx+(i-1);
                xi = schema.xmin + (i)*dx ; yj = schema.ymin + (j)*dy;
                if (v_y(xi,yj,cas) >= 0 ) {
                    if (v_x(xi,yj,cas) >= 0) {
                        coef[0] = (dt*v_y(xi,yj,cas))/dy;
                        coef[1] = (dt*v_x(xi,yj,cas))/dx;
                        coef[2] = 1 - (coef[0]+coef[1]);
                        coef[3] = 0; 
                        coef[4] = 0;
                    }
                    else {
                        coef[0] = (dt*v_y(xi,yj,cas))/dy;
                        coef[1] = 0;
                        coef[2] = 1 -(dt*v_y(xi,yj,cas))/dy + (dt*v_x(xi,yj,cas))/dx;
                        coef[3] = -(dt*v_x(xi,yj,cas))/dx; 
                        coef[4] = 0;
                    }
                }
                else {
                    if (v_x(xi,yj,cas) >= 0) {
                        coef[0] = 0;
                        coef[1] = (dt*v_x(xi,yj,cas))/dx;
                        coef[2] = 1 - (dt*v_x(xi,yj,cas))/dx + (dt*v_y(xi,yj,cas))/dy ;
                        coef[3] = 0; 
                        coef[4] = -(dt*v_y(xi,yj,cas))/dy;
                    } 
                    else {
                        coef[0] = 0;
                        coef[1] = 0;
                        coef[2] = 1 + (dt*v_x(xi,yj,cas))/dx + (dt*v_y(xi,yj,cas))/dy;
                        coef[3] = -(dt*v_x(xi,yj,cas))/dx; 
                        coef[4] = -(dt*v_y(xi,yj,cas))/dy;
                    }
                }
                
                if (j==1) {
                    if (i==1){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
                else if (j==ny) {
                       if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                }
                else {
                    if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx) {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
            }
        }
        free(coef); 
    }
    // Schéma implicite centré
    else if (s==1) {
        double *coef = (double *)malloc(5*sizeof(double));
        for (int j=1; j<=ny; ++j) {
            for (int i=1; i<=nx; ++i) {
                int I = (j-1)*nx+(i-1);
                coef[0] = -(dt*v_y(schema.xmin+i*dx,schema.ymin+j*dy,cas))/(2*dy);
                coef[1] = -(dt*v_x(schema.xmin+i*dx,schema.ymin+j*dy,cas))/(2*dx);
                coef[2] = 1 ;
                coef[3] = (dt*v_x(schema.xmin+i*dx,schema.ymin+j*dy,cas))/(2*dx);
                coef[4] = (dt*v_y(schema.xmin+i*dx,schema.ymin+j*dy,cas))/(2*dy);

                if (j==1) {
                    if (i==1){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
                else if (j==ny) {
                       if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                }
                else {
                    if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx) {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
            }
        }
        free(coef); 
    }
    // Schéma implicite décentré (à gauche ou à droite)
    else if (s==2) {
        double *coef = (double *)malloc(5*sizeof(double));
        for (int j=1; j<=ny; ++j) {
            for (int i=1; i<=nx; ++i) {
                int I = (j-1)*nx+(i-1);
                xi = schema.xmin + (i)*dx ; yj = schema.ymin + (j)*dy;
                if (v_y(xi,yj,cas) >= 0 ) {
                    if (v_x(xi,yj,cas) >= 0) {
                        coef[0] = - (dt*v_y(xi,yj,cas))/dy;
                        coef[1] = - (dt*v_x(xi,yj,cas))/dx;
                        coef[2] = 1 - (coef[0]+coef[1]);
                        coef[3] = 0; 
                        coef[4] = 0;
                    }
                    else {
                        coef[0] = -(dt*v_y(xi,yj,cas))/dy;
                        coef[1] = 0;
                        coef[2] = 1 +(dt*v_y(xi,yj,cas))/dy - (dt*v_x(xi,yj,cas))/dx;
                        coef[3] = +(dt*v_x(xi,yj,cas))/dx; 
                        coef[4] = 0;
                    }
                }
                else {
                    if (v_x(xi,yj,cas) >= 0) {
                        coef[0] = 0;
                        coef[1] = -(dt*v_x(xi,yj,cas))/dx;
                        coef[2] = 1 + (dt*v_x(xi,yj,cas))/dx - (dt*v_y(xi,yj,cas))/dy ;
                        coef[3] = 0; 
                        coef[4] = +(dt*v_y(xi,yj,cas))/dy;
                    } 
                    else {
                        coef[0] = 0;
                        coef[1] = 0;
                        coef[2] = 1 - (dt*v_x(xi,yj,cas))/dx - (dt*v_y(xi,yj,cas))/dy;
                        coef[3] = (dt*v_x(xi,yj,cas))/dx; 
                        coef[4] = (dt*v_y(xi,yj,cas))/dy;
                    }
                }
                
                if (j==1) {
                    if (i==1){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[(ny-1)*nx+I] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
                else if (j==ny) {
                       if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else if (i==nx){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I-(ny-1)*nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I-(ny-1)*nx];
                    }
                }
                else {
                    if (i==1){
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[j*nx-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                    else if (i==nx) {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1-nx] + coef[4]*u[I+nx];
                    }
                    else {
                        res[I] = coef[0]*u[I-nx] + coef[1]*u[I-1] + coef[2]*u[I] + coef[3]*u[I+1] + coef[4]*u[I+nx];
                    }
                }
            }
        }
        free(coef); 
    }

}

// Fonction pour calculer le produit scalaire
double produit_sc(double *u, double *v, int n) {
    double res = 0.;
    for (int i = 0; i < n; ++i) {
        res += u[i] * v[i];
    }
    return res;
}

// Fonction pour calculer la somme de deux vecteurs 
void somme_vec(double *u, double *v, double *res, int n){
    for (int i = 0; i < n; ++i) {
        res[i] = u[i] + v[i];
    }
}

// Fonction pour calculer la différence de deux vecteurs 
void diff_vec(double *u, double *v, double *res, int n){
    for (int i = 0; i < n; ++i) {
        res[i] = u[i] - v[i];
    }
}

// Fonction pour multiplier un vecteur par un scalaire 
void scal_vec(double *u, double a, double *res, int n){
    for (int i = 0; i < n; ++i) {
        res[i] = a*u[i];
    }
}

// Fonction pour copier un vecteur 
void copie_vec(double *u, double *v, int n){ 
    for (int i=0; i<n; ++i){
        v[i]=u[i];
    }
}

// Implémentation du gradient biconjugué
void BiCGSTAB(double *b, int N, double tol, int conv, double *solu, Schema schema,int sch, int cas) {
    double *r0 = (double *)malloc(N * sizeof(double));
    double *r0_chapo = (double *)malloc(N * sizeof(double));
    double *p = (double *)malloc(N * sizeof(double));
    double *v = (double *)malloc(N * sizeof(double));
    double *h = (double *)malloc(N * sizeof(double));
    double *s = (double *)malloc(N * sizeof(double));
    double *t = (double *)malloc(N * sizeof(double));
    double *x = (double *)malloc(N * sizeof(double));
    double rho0, alpha, omega, beta, rho1;
    int i;
    
    for (int i=0; i<N; ++i){
        x[i]=0;
    }

    // Etape 1 : r0 = b-A*x0
    produit_mv(x, r0, schema, sch,cas); 
    diff_vec(b,r0,r0,N);

    
    // Etape 2 : r0_chapo = r0 
    copie_vec(r0,r0_chapo,N);


    //Etape 3 : rh0 = ps(r0_chapo,r0)+

    rho0 = produit_sc(r0_chapo,r0,N);

    //Etape 4 : p0 = r0

    copie_vec(r0,p,N);

    //Etape 5 : Boucle 

    for (i = 0; i < conv; ++i) {
        //Etape 5.1 

        produit_mv(p,v,schema, sch,cas);


        //Etape 5.2 

        alpha  = rho0/produit_sc(r0_chapo,v,N);

        //Etape 5.3

        scal_vec(p,alpha,h,N);
        somme_vec(x,h,h,N);

        
        //Etape 5.4 

        scal_vec(v,alpha,s,N); 
        diff_vec(r0,s,s,N); 

        if (produit_sc(s,s,N)<tol){

            copie_vec(h,x,N); 
            copie_vec(x,solu,N);
            break; 
                printf("je suis arete à 5.4\n");

        }
        else{
            //Etape 5.6

            produit_mv(s,t,schema,sch,cas);


            //Etape 5.7

            omega = produit_sc(t,s,N)/produit_sc(t,t,N); 


            //Etape 5.8

            scal_vec(s,omega,x,N);    
            somme_vec(h,x,x,N);


            //Etape 5.9

            scal_vec(t,omega,r0,N); 
            diff_vec(s,r0,r0,N);

            if (produit_sc(r0,r0,N)<tol) {
                copie_vec(x,solu,N);
                break; 
                printf("je suis arete à 5.9\n");
            }

            else{    
                //Etape 5.11

                rho1 = produit_sc(r0_chapo,r0,N); 


                //Etape 5.12

                beta = (rho1/rho0)*(alpha/omega); 
                rho0 = rho1; 


                //Etape 5.13

                for (int j = 0; j < N; ++j) {
                        p[j] = r0[j] + beta * (p[j] - omega * v[j]);
                    }
            }


        }
    }

                



    free(r0);
    free(r0_chapo);
    free(p);
    free(v);
    free(h);
    free(s);
    free(t);
        
}


// Condition initiale pour les différents cas tests 

// Translation d'une gaussienne 
double trans_gauss(double x, double y) {
    double num_x = pow(x , 2); 
    double num_y = pow(y, 2); 
    double denom = 0.0075;
    double exponent = -(num_x / denom) - (num_y / denom);

    return exp(exponent);
}

// Translation d'un cylindre
double cylindre1(double x, double y){
    double *vecteur = (double *)malloc(2 * sizeof(double));
    double norme;
    vecteur[0] = x; 
    vecteur[1] = y; 
    norme = sqrt(produit_sc(vecteur,vecteur,2)); 
    if (norme<=0.4) {
        return 1.; 
    }
    else {
        return 0.;
    }
}

// Rotation d'un cylindre 
double cylindre2(double x, double y){
    double *vecteur = (double *)malloc(2 * sizeof(double));
    double norme;
    vecteur[0] = x; 
    vecteur[1] = y; 
    norme = sqrt(produit_sc(vecteur,vecteur,2)); 
    if (norme<=0.2) {
        return 1.; 
    }
    else {
        return 0.;
    }
}




int main() {

    clock_t start, end;
    double cpu_time_used;

    start = clock();
    
    Schema EE_DESC; 
    Schema EI_CENT; 
    Schema EI_DESC; 

    Schema schema;
    int s;
    int cas;

    printf("0 pour schéma explicite décentré\n");
    printf("1 pour schéma implicite centré\n");
    printf("2 pour schéma implicite décentré\n");
    
    printf("\n");

    printf("Choisissez le numéro du schéma: \n");
    scanf("%d",&s);

    printf("\n");

    printf("1 pour la translation d'une gaussienne\n");
    printf("2 pour la translation d'un cylindre\n");
    printf("3 pour la rotation d'un cylindre\n");

    printf("\n");

    printf("Choisissez le numéro du cas test: \n");
    scanf("%d",&cas);

    
    double x_min, y_min, x_max, y_max,t_fin; 
    int n_x,n_y;
    

    // Paramétres des différents cas tests
    if (cas == 1){
        x_min = -1; 
        x_max = 1; 
        y_min = -0.5; 
        y_max = 0.5; 
        t_fin = 2;
    }
    else if (cas == 2){
        x_min = -1; 
        x_max = 1; 
        y_min = -1; 
        y_max = 1; 
        t_fin = 4;
    }
    else if (cas == 3){
        x_min = -1; 
        x_max = 1; 
        y_min = -1; 
        y_max = 1; 
        t_fin = 5;
    }

    // Paramétres de la grille (à augmenter pour raffiner le maillage)
    n_x = 500; 
    n_y = 500; 



    
    initialize_schema(&EE_DESC, n_x, n_y, x_min, x_max, y_min, y_max, t_fin,cas);
    initialize_schema(&EI_CENT, n_x, n_y, x_min, x_max, y_min, y_max, t_fin,cas);
    initialize_schema(&EI_DESC, n_x, n_y, x_min, x_max, y_min, y_max, t_fin,cas);


    
    if (s == 0) {
        schema = EE_DESC; 
    }
    else if (s == 1) {
        schema = EI_CENT; 
    }
    else if (s == 2) { 
        schema = EI_DESC;
    }
    

    int nx = schema.nx ;
    int ny = schema.ny; 
    int nt = schema.nt; 
    
    double *vecteur = (double *)malloc(nx * ny * sizeof(double));    
    double *res = (double *)malloc(nx * ny * sizeof(double));    
    double *vect1 = (double *)malloc(5*sizeof(double));
    double *vect2 = (double *)malloc(5*sizeof(double));
    double *somme = (double *)malloc(5*sizeof(double));
    double ps;
    double *u0_imp = (double *)malloc(nx * ny * sizeof(double));
    double *u0_exp = (double *)malloc(nx * ny * sizeof(double));
    double *inc = (double *)malloc(nx * ny * sizeof(double));
    double *solution_imp = (double *)malloc(nx * ny * sizeof(double));
    double *solution_exp = (double *)malloc(nx * ny * sizeof(double));
    double *x0 = (double *)malloc(nx * ny * sizeof(double));
    double xi, yi, maxo;
    double dx,dy,dt; 

    dx = schema.dx; dy = schema.dy; dt = schema.dt; 



    // Choix du cas test 
    if ( cas == 1){

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_exp[I] = trans_gauss(schema.xmin + i*dx,schema.ymin + j*dy);
            }
        }

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_imp[I] = trans_gauss(schema.xmin+i*dx,schema.ymin+j*dy);
            }
        }

    }
    else if ( cas==2 ){

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_exp[I] = cylindre1(schema.xmin + i*dx,schema.ymin + j*dy);
            }
        }

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_imp[I] = cylindre1(schema.xmin+i*dx,schema.ymin+j*dy);
            }
        }

    }
    else if ( cas==3 ){

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_exp[I] = cylindre2(schema.xmin/2 + i*dx,schema.ymin/2 + j*dy);
            }
        }

        for (int j=1; j<=ny; ++j){
            for (int i=1; i<=nx; ++i){
                int I = (j-1)*nx+(i-1);
                u0_imp[I] = cylindre2(schema.xmin/2+i*dx,schema.ymin/2+j*dy);
            }
        }

    }
    



    FILE *file;
char filename[256]; 



nt = 100;
printf("nt = %d",nt );

for (int k = 0; k < nt; ++k) {

    if (s==0) {
        produit_mv(u0_exp, solution_exp,schema,s,cas);
        copie_vec(solution_exp, u0_exp, nx * ny);
    }

    else if (s==1 || s == 2 ){
        BiCGSTAB(u0_imp, nx*ny, pow(10,-6), 2000, solution_imp,schema,s,cas);
        copie_vec(solution_imp,u0_imp,nx*ny);
    }

    // if (i%100 == 0) {
    sprintf(filename, "./Results/sol.%d.dat", k);

    file = fopen(filename, "w");
    if (file == NULL) {
        perror("Erreur lors de l'ouverture du fichier");
        continue; 
    }

    if (s==0) {
        
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int I = (j - 1) * nx + (i - 1);
                fprintf(file, "%f %f %f\n", schema.xmin+i*schema.dx, schema.ymin+j*schema.dy, solution_exp[I]);
            }
        }

    }
    else if (s==1 || s == 2) {
        

           
        for (int j = 1; j <= ny; ++j) {
            for (int i = 1; i <= nx; ++i) {
                int I = (j - 1) * nx + (i - 1);
                fprintf(file, "%f %f %f\n", schema.xmin+i* dx, schema.ymin+j* dy, solution_imp[I]);
            }
        }


    }

    fclose(file);
    // }
}

    end = clock();

    // Calcul du temps d'exécution en secondes
    cpu_time_used = ((double) (end - start)) / CLOCKS_PER_SEC;

    // Affichage du temps d'exécution
  
    printf("Le temps d'exécution est de %f secondes\n", cpu_time_used);


    return 0;
}
    

