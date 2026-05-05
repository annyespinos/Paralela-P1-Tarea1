#include <stdio.h>
#include <stdlib.h> 
#include <string.h>
#include <math.h>
#include <time.h>
#include <mpi.h>
 

unsigned char** rMemoria(int fl, int cl);
void Leer (unsigned char** mx, char* img, int fl, int cl);
void Escribir (unsigned char** mx, int fl, int cl);
int cMedia(unsigned char** m, int i, int j);
int cMediana(unsigned char** m, int i, int j);
int cSobel(unsigned char** m, int i, int j);
void Imprimir(char* f,int fl,int cl,int nproces,char* modo,double seg,double tLectura,double tEscritura,double tMPI);


int main(int argc, char *argv[]){
	
	clock_t iEscrbir,fEscribir,iLeer,fLeer,iMPI,fMPI;
    clock_t cl=clock();
	
    unsigned char** m;
    unsigned char** mR;
	unsigned char** mReparto;
	
    char* f=argv[1];
	char* modo=argv[4]; //coger del usuario el "modo" (sobel o media)
    int fl=atoi(argv[2]); //coger del usuario las filas
    int col=atoi(argv[3]); //coger del usuario las columnas
	int i,j;
	
    double seg,tEscritura,tLectura,tMPI; //para las funciones
	
	//Variables para MPI
	int myrank,nproces,fl_div,corte,ad;
	
	iMPI = clock(); //el relojito
	MPI_Init(&argc,&argv);//inicializacion mpi aqui antes de &myrank y &nproces	
	MPI_Comm_size(MPI_COMM_WORLD,&nproces); //para numero de procesos
	MPI_Comm_rank(MPI_COMM_WORLD,&myrank); //para el rango
	//Repartimos las filas para que cada uno procese su parte correspondiente 
	fl_div=((fl)/nproces)+2;	
	corte=((fl)/nproces);
	ad= fl%nproces;
	
	//Reservamos memoria para la matriz de resultados donde alojaremos los datos  
	mR=rMemoria(fl,col);
	//reserva de memoria para la matriz de reparto para recibir los datos del proceso 0
	mReparto=rMemoria(fl_div,col+2);
	if(myrank==(nproces-1)){
		mReparto = rMemoria((fl_div+ad),col+2);
	}
	MPI_Status status;
	if(myrank==0){ //El proceso 0 reserva para la matriz y lee el fichero
	
		m=rMemoria(fl+2,col+2); //Reserva memoria para la matriz con 2 filas y 2 columnas mas para poner la imagen en el centro
		iLeer=clock(); 
		Leer(m,f,fl,col);
		fLeer = clock();   		

        //para rellenar los bordes de la extension simetrica
        m[0][0]=m[2][2];
        m[0][col+1]=m[2][col-1];
        m[fl+1][0]=m[fl-1][2];
        m[fl+1][col+1]=m[fl-1][col-1];

        for(int i=1;i<=fl;i++){
            m[i][0]=m[i][2];
            m[i][col+1]=m[i][col-1];
        }
        for(int j=1;j<=col;j++){
            m[0][j]=m[2][j];
            m[fl+1][j]=m[fl-1][j];
        }
		//Le asignamos al cero sus elementos corespondientes
		for(i=0;i<fl_div;i++)
			mReparto[i]=m[i];	
		//El cero envia a cada proceso sus elementos correspondientes	
		for(j=1;j<nproces;j++){
			if(j!=(nproces-1)){	//si no soy el ultimo proceso hago esto
				for(i=0;i<fl_div; i++)
					//Aqui envio a cada proceso sus filas correspondientes.	
					MPI_Send(m[(corte*j)+i],col+2,MPI_UNSIGNED_CHAR,j,99,MPI_COMM_WORLD);
					//empiezo a enviar en m[(corte*j)+i], tamaño col+2, tipo unsigned char, envio a j
			}
			else{//si soy el ultimo proceso hago esto
				for(i=0;i<fl_div+ad;i++)
					//Este send de aqui controla las filas adicionales.
					MPI_Send(m[(corte*j)+i],col+2,MPI_UNSIGNED_CHAR,j,99,MPI_COMM_WORLD);
					//empiezo a enviar en m[(corte*j)+i], tamaño col+2, tipo unsigned char, envio a j
			}
		}			
		
	} 
	else{
		//Aqui todos los procesos exceptuando el 0 guardaran su informacion en la matriz reparto
		if(myrank!=(nproces-1)){ //si no soy el ultimo proceso hago esto
			for(i=0;i<fl_div;i++)
				//Zona de recepcion de los datos
				MPI_Recv(mReparto[i],col+2,MPI_UNSIGNED_CHAR,0,99,MPI_COMM_WORLD,&status);
				//empiezo a recibir en mReparto[i], tamaño col+2, tipo unsigned char, recibo del 0
		}
		else{ //si soy el ultimo proceso hago esto
			for(i=0;i<fl_div+ad;i++) 
				//Zona de recepcion de los datos controlando filas adicionales.
				MPI_Recv(mReparto[i],col+2,MPI_UNSIGNED_CHAR,0,99,MPI_COMM_WORLD,&status);
				//empiezo a recibir en mReparto[i], tamaño col+2, tipo unsigned char, recibo del 0				
		}		
	}
	
    //despues de haber elegido el metodo de procesado (media, sobel)
	//por aqui pasan todos los procesos incluido el 0 para procesar sus datos
    if(strcmp(modo,"Media")==0){ //strcmp para comparar dos strings para saber si es media o sobel el tipo de procesamiento
        if(myrank!=(nproces-1)){ //si no soy el ultimo proceso hago esto
			for(i=1;i<fl_div-1;i++){ //para recorrer la matriz
				for(j=1;j<col+1;j++) //para recorrer la matriz
					mR[i-1][j-1]=cMedia(mReparto,i,j); //llamo a la funcion cMedia											
			}
        }
		else{//si soy el ultimo proceso hago esto
			for(i=1;i<(fl_div+ad)-1;i++){ //para recorrer la matriz
				for(j=1;j<col+1;j++) //para recorrer la matriz
					mR[i-1][j-1]= cMedia(mReparto,i,j);	//llamo a la funcion cMedia				
			}
				
		}		
    }
    else if(strcmp(modo,"Sobel")==0){ //strcmp para comparar dos strings para saber si es media o sobel el tipo de procesamiento
        if(myrank!=(nproces-1)){//si no soy el ultimo proceso hago esto
			for(i=1;i<fl_div-1;i++){ //para recorrer la matriz
				for(j=1;j<col+1;j++) //para recorrer la matriz
					mR[i-1][j-1]=cSobel(mReparto,i,j);	//llamo a la funcion cSobel															
			}
        }
		else{//si soy el ultimo proceso hago esto
			for(i=1;i<(fl_div+ad)-1;i++){ //para recorrer la matriz
				for(j=1;j<col+1;j++) //para recorrer la matriz
					mR[i-1][j-1]=cSobel(mReparto,i,j); //llamo a la funcion cSobel				
										
			}
				
		} 
    }
    else{
        printf("Este modo no existe"); //si se ha escogido algo que no es la media ni el sobel te dice que no es correcto
        return 0; //sale del programa
    }

	//Una vez salgan todos los procesos, todos menos el 0 enviaran sus datos al 0.
	if(myrank!=0){//si no soy el proceso 0
		if(myrank!=(nproces-1)){ //si no soy el ultimo proceso hago esto
			for(j=0;j<corte;j++)
				//Send de datos al 0
				MPI_Send(mR[j],col,MPI_UNSIGNED_CHAR,0,99,MPI_COMM_WORLD);
				//empiezo a enviar en mR[j], tamaño col, tipo unsigned char, envio a proceso 0
		}
		else{//si soy el proceso 0
			for(j=0;j<corte+ad;j++)
				//Send de datos al 0 controlando las filas adicionales.
				MPI_Send(mR[j],col,MPI_UNSIGNED_CHAR,0,99,MPI_COMM_WORLD);
				//empiezo a enviar en mR[j], tamaño col, tipo unsigned char, envio a proceso 0				
		}	
	}
	else{
		//Una vez aqui controlamos que los procesos vayan en orden e introduzcan sus datos de forma ordenada en la maatrizRresultado controlada por el proceso 0.
		for(i=1;i<nproces;i++){
			if(i!=(nproces-1)){//si no soy el ultimo proceso hago esto
				for(j=0;j<corte;j++)
					//El proceso 0 recive los datos y los coloca en sus filas correspondientes
					MPI_Recv(mR[(corte*i)+j],col,MPI_UNSIGNED_CHAR,i,99,MPI_COMM_WORLD,&status);
					//empiezo a recibir en mR[(corte*i)+j], tamaño col, tipo unsigned char, recibo del todos los procesos	
			}
			else{//si soy el ultimo proceso hago esto
				for(j=0; j<corte+ad;j++)
					//El proceso 0 recive los datos y los coloca en sus filas correspondientes, controlando filas adicionales.
					MPI_Recv(mR[(corte*i)+j],col,MPI_UNSIGNED_CHAR,i,99,MPI_COMM_WORLD,&status);
					//empiezo a recibir en mR[(corte*i)+j], tamaño col, tipo unsigned char, recibo del todos los procesos	
			}
		}
		
		iEscrbir=clock();    
		Escribir(mR,fl,col);
		fEscribir=clock();
		fMPI=clock();		
		
		tMPI=(double)(fMPI-iMPI)*1000/CLOCKS_PER_SEC; //el reloj 
		tEscritura=(double)(fEscribir-iEscrbir)*1000/CLOCKS_PER_SEC;
		seg=(double)(clock()-cl)*1000/CLOCKS_PER_SEC;
		tLectura=(double)(fLeer-iLeer)*1000/CLOCKS_PER_SEC;
		
		Imprimir(f,fl,col,nproces,modo,seg,tLectura,tEscritura,tMPI); //llamo a la funcion imprimir con los printf
	}
			
	MPI_Finalize(); 
	//aqui paro mpi porque ya he distribuido los datos
	//lo siguiente es el procesamiento en secuencial  y para eso no hace falta mpi			
    return 0;    
}
    //Funcion para resrevar memoria de las matrices dependiendo de filas y columnas 
	unsigned char** rMemoria(int fl, int col){ //luego en la llamada de esta funcion le sumo
	
	//reserva para la matriz 
    unsigned char** m= (unsigned char**)malloc(fl * sizeof(unsigned char*)); //el tamaño son las filas por eso multiplico por las filas	
    if(m==NULL){ //esta comprobacion no es necesaria pero bueno
		printf("Error");
        return 0;
    }
    for (int i=0;i<fl;i++){ //for para reservar cada fila (altura)
       m[i]=(unsigned char*)malloc(col*sizeof(unsigned char)); //
       if(m[i] == NULL){//esta comprobacion tampoco es necesaria pero bueno
		    printf("No se ha podido reservar memoria: \n");
		    exit(1);	
		} 
    }
    return m;
}
    //escribir en el fichero 
	void Leer(unsigned char** mx,char* img,int fl,int cl){
	FILE *f=fopen(img, "rb");
		
	for(int i=0;i<fl;i++){			
        fread(mx[i],sizeof(unsigned char),cl,f); //esto podria haberlo metido en el malloc pero en una funcion tambien sirve	          
		//para leer y escribir en toda la matriz auxiliar con una sola instruccion
		//voy al archivo "f"
		//cojo de columnas en columnas
        //el dato ocupa lo q ocupa un sizeof(unsigned char)
        //y lo meto en la matriz
        //para coger pixel a pixel
	}
	//printf("%d",fl); //porque me habia liado y he 
	fclose(f);
}
    //escribo en el fichero ahora que ya he terminado
	void Escribir(unsigned char** mx,int fl,int col){
    
	FILE *img=fopen("imagen.raw","wb");	//escribo en binario
	unsigned char buffer;
	
	for(int i=0;i<fl;i++){	     
        fwrite(mx[i],sizeof(buffer),fl,img);
		//para escribir datos de la matriz a la que apunto		
	}
	fclose(img);
}
//para procesar la Media 
int cMedia(unsigned char** m, int i, int j){
	
	int Media;
	   	  
	Media=1;
    Media = Media + m[i-1][j-1];
	Media = Media + m[i-1][j];	 
	Media = Media + m[i-1][j+1];
	Media = Media + m[i][j-1];	
    Media = Media + m[i][j]; //cuadrado del medio
	Media = Media + m[i][j+1];	
	Media = Media + m[i+1][j-1];	
	Media = Media + m[i+1][j];	
	Media = Media + m[i+1][j+1];
    Media= Media/9; //porque hay 9 cuadraditos
	//se suma todo y luego se divide entre 9
	
	return Media;	
}
//ordenar burbuja
void Bubblesort(int V[], int tam){
	
    unsigned long int temp;
	int k,l;

    for(k=0;k<tam;k++){ 
        for(l=0;l<tam-1;l++){
			if(V[l] > V[l+1]){
				
				temp=V[l];
                V[l]=V[l+1];
                V[l+1]=temp;
				
            }
        }
    }
}

//SOBEL
int cSobel(unsigned char** m,int i,int j){  
 
    int c=0;
    int f=0;
	int Sobel=0;
    int valor=0;
    int F=0; 
	int C=0;
	
    valor= m[i-1][j-1]; //cuadrado esquina superior izquierda
    c = c+(valor*-1); //a la matriz C 
    f = f+(valor*-1); 
	
    valor = m[i-1][j]; //cuadrado del medio de arriba
    c = c+(valor*0);
    f = f+(valor*-2);	
  
    valor = m[i-1][j+1]; //cuadrado esquina inferior izquierda
    c = c+(valor*1);
    f = f+(valor*-1);
   
    valor = m[i][j-1]; //cuadrado a la izquierda del del medio
    c = c+(valor*-2);
    f = f+(valor*0);	
    
    valor = m[i][j]; //cuadrado del medio
    c = c+(valor*0);
    f = f+(valor*0);	
    
    valor = m[i][j+1]; //cuadrado a la derecha del del medio
    c = c+(valor*2);
    f = f+(valor*0);	
    
    valor = m[i+1][j-1]; //esquina inferior izquierda 
    c = c+(valor*-1);
    f = f+(valor*1);	
    
    valor = m[i+1][j]; //cuadrado medio de abajo
    c = c+(valor*0);
    f = f+(valor*2);	
    
    valor = m[i+1][j+1]; //cuadrado esquina inferior derecha
    c = c+(valor*1);
    f = f+(valor*1);

    F=pow(f,2);//elevar al cuadrado
    C=pow(c,2); //elevar al cuadrado
    Sobel=F+C; //la suma de la formula

    Sobel= sqrt(Sobel); //formula del enunciado sqrt (C^2 + F^2)

    return Sobel;    
}
//imprimir el fichero con los resultados
void Imprimir(char* f,int fl,int cl,int nproces,char* modo,double seg,double tLectura,double tEscritura,double tMPI){
	
	FILE *fResultado=fopen("Resultado.txt","w");
	
    fprintf(fResultado,"******RESULTADO******\n");
	fprintf(fResultado,"Ejecucion: '%s' '%i' '%i' '%s'\n",f,fl,cl,modo);
    fprintf(fResultado,"Tiempo de lectura de la matriz: %.4f ms\n",tLectura);
	fprintf(fResultado,"Tipo de procesamiento elegido (media, sobel): %s\n",modo);
	fprintf(fResultado,"Tiempo de escritura de la matriz en modo %s: %.4f ms\n",modo,tEscritura);
    fprintf(fResultado,"Tiempo de ejecucion usando el modo %s: %.4f ms\n",modo,seg);
	fprintf(fResultado,"Procesos: %i\n",nproces);
	//fprintf(fResultado,"Tiempo paralelo: %.4f ms\n",tMPI);
	
	fclose(fResultado); //cerrar fichero
	
	/*for(int i=0; i<fl+2; i++){ //for para las filas
     //en la matriz imagen la altura(filas) tienen 2 mas
		free(m[i]);
	}
    free(m);
	*/
}



 

