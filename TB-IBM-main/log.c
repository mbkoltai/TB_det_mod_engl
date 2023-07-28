#include "log.h"

#include <stdlib.h>
#include <stdarg.h>
#include <string.h>

static Logger *default_logger=NULL;
LOG_LEVEL default_logger_level = LOG_INFO;

Logger* logger_new(char* name, char* filename, LOG_LEVEL level) {
  FILE *fp = stderr;
  if (filename != NULL)
    fp =  fopen(filename,"w");
  if (fp == NULL) {
    fprintf(stderr,"ERROR: Couldn't open log file %s\n", filename);
    return NULL;
  }
  Logger *lg = (Logger*)malloc(sizeof(Logger));
  // lg->name  = name;
  lg->name = (char*)malloc(strlen(name)+1);
  strcpy(lg->name, name);
  // lg->filename = filename;
  if (filename) {
    lg->filename = (char*)malloc(strlen(filename)+1);
    strcpy(lg->filename, filename);
  } else {
    lg->filename = NULL;
  }
  lg->level = level;
  lg->fp = fp;
  return lg;
}

void logger_close(Logger* logger) {
  if (logger != NULL){
    if (logger->fp != NULL)
      fclose(logger->fp);
    logger->fp = NULL;
  }
}

void logger_free(Logger* logger) {
  if (logger==NULL) return;
  logger_close(logger);
  free(logger);
}

void logger_set_level(Logger* l, LOG_LEVEL level) {
  if (l == NULL) {
    fprintf(stderr,"Error in logger_set_level: NULL logger\n");
    return;
  }
  l->level = level;
  return;
}

void logger_log(Logger* logger, LOG_LEVEL level, const char *file, int line, const char *fmt, ...) {
  if (level > logger->level) return;
  FILE* fp = (logger->fp==NULL) ? stderr: logger->fp;
  va_list ap;
  va_start(ap, fmt);
  vfprintf(fp, fmt, ap);
  va_end(ap);
  fprintf(fp, "\n");
  fflush(fp);

}



bool log_open(char* filename, LOG_LEVEL level) {
  default_logger = logger_new("Default",filename,level);
  default_logger_level = level;
  return (default_logger == NULL); // 0 if ok, 1 if error
}

bool log_is_open() {
  return (default_logger != NULL);
}

void log_close() {
  if (default_logger != NULL)
    logger_close(default_logger);
}

void log_free() {
  logger_free(default_logger);
}

void log_set_level(LOG_LEVEL level) {
  default_logger_level = level;
}

// may use file and line
void log_log(LOG_LEVEL level, const char *file, int line, const char *fmt, ...) {
  FILE* fp;
  va_list ap;

  if (level > default_logger_level) return;
  fp = (default_logger == NULL) ? stdout : default_logger->fp;

  va_start(ap, fmt);
  vfprintf(fp, fmt, ap);
  va_end(ap);
  fprintf(fp, "\n");  
  if (fp!=stdout) {
    va_start(ap, fmt);
    vfprintf(stdout, fmt, ap);
    fprintf(stdout, "\n");
    va_end(ap);
  }
  //if (fp!=stderr) vfprintf(stderr, fmt, ap); // log to screen  

  fflush(fp);
}

