#ifndef LOG_INCLUDED
#define LOG_INCLUDED

#include <stdbool.h>
#include <stdio.h>

typedef enum { LOG_ERROR=1, LOG_WARNING=2, LOG_INFO=3, LOG_DEBUG=4 } LOG_LEVEL;

typedef struct {
  char* name;
  char* filename;
  FILE *fp;
  LOG_LEVEL level;
} Logger;

Logger* logger_new(char* name, char* filename, LOG_LEVEL level);

void logger_close(Logger* logger);
void logger_free(Logger* logger);
void logger_set_level(Logger* logger, LOG_LEVEL level);
void logger_log(Logger* logger, LOG_LEVEL level, const char *file, int line, const char *fmt, ...);

#define logger_log_debug(l,...) logger_log(l, LOG_DEBUG, __FILE__, __LINE__, __VA_ARGS__)
#define logger_log_info(l,...)  logger_log(l, LOG_INFO,  __FILE__, __LINE__, __VA_ARGS__)
#define logger_log_warning(l,...)  logger_log(l, LOG_WARNING,  __FILE__, __LINE__, __VA_ARGS__)
#define logger_log_error(l,...) logger_log(l, LOG_ERROR, __FILE__, __LINE__, __VA_ARGS__)

#define log_debug(...)   log_log(LOG_DEBUG,   __FILE__, __LINE__, __VA_ARGS__)
#define log_info(...)    log_log(LOG_INFO,    __FILE__, __LINE__, __VA_ARGS__)
#define log_warning(...) log_log(LOG_WARNING, __FILE__, __LINE__, __VA_ARGS__)
#define log_error(...)   log_log(LOG_ERROR,   __FILE__, __LINE__, __VA_ARGS__)


bool log_open(char* filename, LOG_LEVEL level);
bool log_is_open();
void log_close();
void log_free();
void log_set_level(LOG_LEVEL level);

void log_log(LOG_LEVEL level, const char *file, int line, const char *fmt, ...);


#endif
