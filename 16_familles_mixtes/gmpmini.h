// Prototypes minimaux de GMP (la bibliotheque est installee sans son en-tete).
typedef struct { int _mp_alloc; int _mp_size; void *_mp_d; } __mpz_struct;
typedef __mpz_struct mpz_t[1];
void __gmpz_init(mpz_t); void __gmpz_clear(mpz_t);
void __gmpz_set_ui(mpz_t, unsigned long); void __gmpz_set(mpz_t, const mpz_t);
void __gmpz_mul_2exp(mpz_t, const mpz_t, unsigned long);
void __gmpz_add_ui(mpz_t, const mpz_t, unsigned long); void __gmpz_sub_ui(mpz_t, const mpz_t, unsigned long);
void __gmpz_tdiv_q_2exp(mpz_t, const mpz_t, unsigned long);
void __gmpz_powm(mpz_t, const mpz_t, const mpz_t, const mpz_t);
int __gmpz_cmp(const mpz_t, const mpz_t); int __gmpz_cmp_ui(const mpz_t, unsigned long);
int __gmpz_jacobi(const mpz_t, const mpz_t);
#define mpz_init __gmpz_init
#define mpz_clear __gmpz_clear
#define mpz_set_ui __gmpz_set_ui
#define mpz_set __gmpz_set
#define mpz_mul_2exp __gmpz_mul_2exp
#define mpz_add_ui __gmpz_add_ui
#define mpz_sub_ui __gmpz_sub_ui
#define mpz_tdiv_q_2exp __gmpz_tdiv_q_2exp
#define mpz_powm __gmpz_powm
#define mpz_cmp __gmpz_cmp
#define mpz_cmp_ui __gmpz_cmp_ui
#define mpz_jacobi __gmpz_jacobi
void __gmpz_mul_ui(mpz_t, const mpz_t, unsigned long);
#define mpz_mul_ui __gmpz_mul_ui
