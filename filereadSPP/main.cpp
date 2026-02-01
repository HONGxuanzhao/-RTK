#include "DECODE.h"

int main() {
    // 指定要解析的日志文件名
    // 请确保路径是正确的，在Windows上可能需要使用双反斜杠'\\'
    std::string filename = "D:\\NovatelOEM20211114-01.log";

    // 创建解码器实例
    Oem7Decoder decoder(filename);

    // 开始处理文件
    decoder.processLogFile();

    return 0;
}
