/* SNAM — códigos de status compartilhados. */
#ifndef SNAM_STATUS_H
#define SNAM_STATUS_H

typedef enum snam_status {
    SNAM_OK = 0,
    SNAM_EDIVZERO,   /* divisão por zero exato */
    SNAM_ENOTREPR,   /* resultado não representável na forma canônica (ex.: 1/(1+π)) */
    SNAM_ERANGE,     /* expoente simbólico fora da faixa */
    SNAM_EPREC,      /* arredondamento não decidido até a precisão máxima */
    SNAM_EPARSE,     /* texto inválido */
    SNAM_ENOMEM,     /* falha de alocação */
    SNAM_EINVAL,     /* argumento inválido */
    SNAM_ELIMIT      /* passou de snam_limits (termos ou bits) */
} snam_status;

const char *snam_status_str(snam_status s);

#endif
